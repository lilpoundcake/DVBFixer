"""Private post-sampling LRD experiment; the original RFD3 prediction is retained."""
import json
import math
from pathlib import Path

import numpy as np
import torch


def boundary_mask(axis, rows, bonds, width=3):
    """Walk physical protein peptide edges from either side of a gap boundary."""
    protein = {tuple(r["atom"]):r["owner"] == "gap" for r in rows
               if r["owner"] in ("gap", "template", "observed") and r["atom"][3] == "CA"}
    generated = {k[:3]:v for k,v in protein.items()}
    neighbors = {r:set() for r in generated}
    frontier = set()
    for i,j,_ in bonds:
        a,b = axis[i],axis[j]
        if a[0]!=b[0] or {a[3],b[3]}!={"N","C"}:continue
        x,y = tuple(a[:3]),tuple(b[:3])
        if x==y or x not in neighbors or y not in neighbors:continue
        neighbors[x].add(y);neighbors[y].add(x)
        if generated[x]!=generated[y]:frontier.update((x,y))
    selected = frontier.copy()
    for _ in range(width-1):
        frontier = {v for u in frontier for v in neighbors[u]} - selected
        selected.update(frontier)
    if not selected:
        raise ValueError("No protein gap boundary")
    return np.array([tuple(a[:3]) in selected for a in axis])


def aligned_prediction(prediction, noisy):
    """Keep the noisy frame rather than transform the reference frame at each step."""
    a,b = (x.detach().cpu().double().numpy()[0] for x in (prediction,noisy))
    u,_,vt=np.linalg.svd((a-a.mean(0)).T@(b-b.mean(0)))
    u[:,-1]*=np.linalg.det(u@vt)
    return torch.as_tensor((a-a.mean(0))@u@vt+b.mean(0),device=noisy.device,dtype=noisy.dtype)[None]


@torch.no_grad()
def refine(model, features, endpoint, root: Path, seed):
    axis=json.loads((root/"source-axis.json").read_text())
    rows=json.loads((root.parent/"axis.json").read_text())
    with np.load(root/"native-example.npz") as example:
        window=boundary_mask(axis,rows,example["bonds"])
    if endpoint.shape!=(1,len(axis),3) or model.training or model.use_classifier_free_guidance:
        raise ValueError("Only a single native EDM inference sample without CFG is supported")
    window=torch.as_tensor(window,device=endpoint.device)
    fixed=~window
    f=dict(features)
    f["is_motif_atom_with_fixed_coord"]=fixed
    token=f["atom_to_token_map"].long()
    fixed_tokens=torch.ones_like(f["is_motif_token_with_fully_fixed_coord"],dtype=torch.bool)
    fixed_tokens[token[window]]=False
    f["is_motif_token_with_fully_fixed_coord"]=fixed_tokens
    center=endpoint[:,fixed].mean(dim=1,keepdim=True)
    reference=endpoint-center
    f["motif_pos"]=torch.where(fixed[:,None],reference[0],0.)
    # Initialize afresh: initial pair embeddings depend on the fixed-coordinate mask.
    init=model.token_initializer(f)
    torch.mps.manual_seed(seed)
    sigma=np.r_[np.linspace(1.5**(1/7),.0016**(1/7),25)**7,0.]
    x=reference.clone()
    x[:,window]+=sigma[0]*torch.randn_like(x[:,window])
    trace=[]
    for s,next_s in zip(sigma,sigma[1:]):
        gamma=.8 if next_s>1. else 0.
        t=s*(1+gamma)
        x[:,fixed]=reference[:,fixed]+s*torch.randn_like(reference[:,fixed])
        noisy=x+1.003*math.sqrt(max(0.,t*t-s*s))*torch.randn_like(x)
        output=model.diffusion_module(X_noisy_L=noisy,t=noisy.new_tensor([t]),f=f,n_recycle=2,**init)
        prediction=aligned_prediction(output["X_L"],noisy)
        x=noisy+1.5*(next_s-t)*(noisy-prediction)/t
        x[:,fixed]=reference[:,fixed]
        if not torch.isfinite(x).all().item():raise ValueError("Nonfinite local denoising step")
        trace.append(dict(sigma=float(s),next_sigma=float(next_s)))
    result=torch.where(window[None,:,None],x+center,endpoint)
    assert torch.equal(result[:,fixed],endpoint[:,fixed])
    np.savez_compressed(root/"junction-refinement.npz",before=endpoint.cpu().numpy(),
                        after=result.cpu().numpy(),mobile=window.cpu().numpy())
    (root/"junction-refinement.json").write_text(json.dumps(dict(seed=seed,steps=trace,
        mobile_atoms=int(window.sum().item()),outside_native_drift_A=0),indent=2))
