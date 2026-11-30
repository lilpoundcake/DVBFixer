"""S0 graph/authority metadata tests, never numerical embedding or native sampling."""
from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import pytest

from dvbfixer.chemical_reconstruction import cycle_topology_graph as graph
from dvbfixer.chemical_reconstruction import cycle_topology_plan as planner
from dvbfixer.chemical_reconstruction.contracts import digest_record
from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_solve_plan import record_bytes
from dvbfixer.chemical_reconstruction.cycle_topology_plan import (
    CycleTopologyPlan,
    audit_cycle_topology_plan,
    compile_cycle_topology_plan,
)
from dvbfixer.chemical_reconstruction.cycle_topology_readback import audit_enumeration
from dvbfixer.chemical_reconstruction.research_decode import decode_research_record
from tests.test_chemical_reconstruction_cycle_contract import mapped_graph, source_case

LEDGER = Path(__file__).parents[1]/'docs/plans/chemical-reconstruction-topology-embedding-controls-v1.json'
CONTROLS = json.loads(LEDGER.read_bytes())['graph_controls']


def case(name='PHE', mask=None, state=None):
    source, anchors = source_case(name, mask, state)
    problem = compile_cycle_problem(source, anchors)
    return problem, compile_cycle_topology_plan(problem)


@pytest.mark.parametrize('control', CONTROLS, ids=[c['id'] for c in CONTROLS])
def test_frozen_graph_control_inventory_and_plane_proof(control):
    index = {a: i for i, a in enumerate(sorted(control['nodes']))}
    edges = tuple(sorted(tuple(sorted((index[a], index[b]))) for a, b in control['edges']))
    inventory = graph.inventory_graph(len(index), edges)
    assert len(inventory.components) == control['expected_components']
    assert inventory.cycle_rank == control['expected_cycle_rank']
    assert sum(b.cyclic for b in inventory.blocks) == control['expected_cyclic_blocks']
    assert len(inventory.edge_blocks) == len(edges)
    for block in inventory.blocks:
        if not block.cyclic:
            continue
        result = graph.enumerate_plane_embeddings(block)
        audit_enumeration(block, result)
        if control['id'] == 'nonplanar-K5-budget-first':
            assert result.status == 'rotation-budget-refused' and result.raw_rotation_count == 7776
            assert not result.embeddings and not result.candidate_count_complete and result.evaluated_rotation_count == 0
        elif control['theoretical_graph_planarity']:
            assert result.status == 'plane-proof-only' and result.embeddings
            for embedding in result.embeddings:
                graph.verify_embedding(block, embedding)
                assert embedding.orientation_tokens == (1, -1)
                assert len(embedding.faces) == len(block.edges)-len(block.nodes)+2
        else:
            assert result.status == 'proven-nonplanar' and result.candidate_count_complete and not result.embeddings


@pytest.mark.parametrize('name,state', [('PHE', 'PHE'), ('TYR', 'TYR'), ('TRP', 'TRP'), ('HIS', 'HIP')])
def test_chemical_aromatic_metadata_and_exact_context_binding(name, state):
    problem, plan = case(name, state=state)
    assert plan.status == 'planned-topology-only'
    assert plan.problem_digest == problem.digest and plan.observations_digest == problem.coverage.observations_digest
    assert plan.graph_digest == problem.coverage.graph_digest
    assert all(b.family == 'aromatic-plane-candidate' for b in plan.blocks)
    assert len(plan.frame_anchors) == 3
    assert len(plan.graph_boundary_edges) == 1
    assert [plan.nodes[a].identity.name for a in plan.generated_islands[0]] == [a.name for a in problem.coverage.variables]
    assert plan.blocks[0].fixed_nodes == ()  # Frame is not a fake observed ring boundary.
    assert any(plan.nodes[b].generated for _, b in plan.blocks[0].attachments)
    assert plan.blocks[0].direct_fixed_neighbours == ()
    audit_cycle_topology_plan(problem, plan)
    assert not plan.coordinates_produced and not plan.embedding_ready and not plan.geometry_approved
    assert not plan.solver_defined and not plan.H_parent_approved and not plan.md_ready and not plan.source_coverage_verified
    assert not hasattr(plan, 'strategy') and not hasattr(plan, 'source') and not hasattr(plan, 'positions')
    if name == 'TRP':
        block = plan.blocks[0]
        assert block.enumeration.candidate_count == 3
        assert sum(e.bounded_faces_edge_fused for e in block.enumeration.embeddings) == 1
        assert 'embedding-or-outer-face-ambiguity-retained' in block.placement_notes


@pytest.mark.parametrize('mask', [('CD',), ('CG',), ('CB',), ('CG', 'CD'), ('CB', 'CD'), ('CB', 'CG'), ('CB', 'CG', 'CD')])
def test_saturated_PRO_is_inventoried_not_flattened_or_reclassified(mask):
    problem, plan = case('PRO', mask=mask)
    assert plan.status == 'unqualified'
    assert plan.reasons == ('nonplanar-embedding-family-not-qualified',)
    assert plan.blocks[0].enumeration.status == 'plane-proof-only'
    audit_cycle_topology_plan(problem, plan)
    assert tuple(plan.nodes[a].identity for island in plan.generated_islands for a in island) == tuple(a for b in problem.coverage.blocks for a in b.atoms)
    if set(mask) == {'CB', 'CD'}:
        assert len(plan.generated_islands) == 2


def test_saved_readback_disables_compiler_enumerator_and_all_coordinate_engines(monkeypatch):
    import numpy as np
    import pdbfixer
    from scipy import optimize

    from dvbfixer.chemical_reconstruction import construction, cycle_initialization, cycle_solver

    problem, plan = case('TRP')
    data = record_bytes(plan)
    def forbidden(*args, **kwargs):
        pytest.fail('S0 readback called a compiler/constructor/optimizer')
    for module, name in ((planner, 'compile_cycle_topology_plan'), (graph, 'inventory_graph'),
        (graph, 'enumerate_plane_embeddings'), (construction, 'propose'),
        (cycle_initialization, 'initialize_cycle_problem'), (cycle_solver, '_solve'),
        (np.linalg, 'solve'), (optimize, 'least_squares'), (pdbfixer, 'PDBFixer')):
        monkeypatch.setattr(module, name, forbidden)
    restored = decode_research_record(data, CycleTopologyPlan)
    assert record_bytes(restored) == data
    audit_cycle_topology_plan(problem, restored)


@pytest.mark.parametrize('mutation', ['pins', 'request-pin', 'source-pin', 'policy-pin', 'context-pin', 'constraints-pin',
    'identity', 'frame', 'islands', 'boundary', 'role', 'element', 'aromatic', 'bond-order',
    'block', 'rank', 'bridge', 'articulation', 'alias', 'edge-block', 'status', 'count', 'placement'])
def test_saved_metadata_tampering_is_rejected(mutation):
    problem, plan = case('TRP')
    with pytest.raises(ValueError):
        if mutation == 'pins':
            bad = replace(plan, observations_digest='0'*64)
        elif mutation in {'request-pin', 'source-pin', 'policy-pin', 'context-pin', 'constraints-pin'}:
            field = {'request-pin': 'request_digest', 'source-pin': 'source_sha256', 'policy-pin': 'policy_digest',
                     'context-pin': 'context_connections_digest', 'constraints-pin': 'constraints_digest'}[mutation]
            bad = replace(plan, **{field: '0'*64})
        elif mutation == 'identity':
            atom = plan.nodes[0]
            bad = replace(plan, nodes=(replace(atom, identity=replace(atom.identity, component=replace(atom.identity.component, chain_id='A'))), *plan.nodes[1:]))
        elif mutation == 'frame':
            bad = replace(plan, frame_anchors=tuple(reversed(plan.frame_anchors)))
        elif mutation == 'islands':
            bad = replace(plan, generated_islands=())
        elif mutation == 'boundary':
            bad = replace(plan, graph_boundary_edges=())
        elif mutation == 'role':
            bad = replace(plan, constraint_roles=())
        elif mutation == 'element':
            bad = replace(plan, nodes=(replace(plan.nodes[0], element='Cl'), *plan.nodes[1:]))
        elif mutation == 'aromatic':
            bad = replace(plan, nodes=(replace(plan.nodes[0], aromatic=not plan.nodes[0].aromatic), *plan.nodes[1:]))
        elif mutation == 'bond-order':
            bad = replace(plan, bonds=(replace(plan.bonds[0], order=2.), *plan.bonds[1:]))
        elif mutation == 'block':
            bad = replace(plan, blocks=())
        elif mutation == 'rank':
            bad = replace(plan, inventory=replace(plan.inventory, cycle_rank=0))
        elif mutation == 'bridge':
            bad = replace(plan, inventory=replace(plan.inventory, bridges=()))
        elif mutation == 'articulation':
            bad = replace(plan, inventory=replace(plan.inventory, articulations=()))
        elif mutation == 'alias':
            bad = replace(plan, inventory=replace(plan.inventory, node_blocks=()))
        elif mutation == 'edge-block':
            bad = replace(plan, inventory=replace(plan.inventory, edge_blocks=()))
        elif mutation == 'status':
            bad = replace(plan, status='unqualified')
        elif mutation == 'count':
            bad = replace(plan, joint_candidate_count=plan.joint_candidate_count+1)
        else:
            bad = replace(plan, blocks=(replace(plan.blocks[0], placement_notes=()),))
        audit_cycle_topology_plan(problem, bad)


@pytest.mark.parametrize('mutation', ['face', 'outer', 'rotation', 'orientation', 'missing', 'duplicate', 'order', 'count', 'counter', 'status'])
def test_plane_proofs_and_exhaustiveness_cannot_be_forged(mutation):
    problem, plan = case('TRP')
    block = plan.blocks[0]
    e = block.enumeration
    with pytest.raises(ValueError):
        first = e.embeddings[0]
        if mutation == 'face':
            e = replace(e, embeddings=(replace(first, faces=tuple(reversed(first.faces))), *e.embeddings[1:]))
        elif mutation == 'outer':
            e = replace(e, embeddings=(replace(first, outer_face=(first.outer_face+1) % len(first.faces)), *e.embeddings[1:]))
        elif mutation == 'rotation':
            e = replace(e, embeddings=(replace(first, rotation=()), *e.embeddings[1:]))
        elif mutation == 'orientation':
            e = replace(e, embeddings=(replace(first, orientation_tokens=(1,)), *e.embeddings[1:]))
        elif mutation == 'missing':
            e = replace(e, embeddings=e.embeddings[:-1])
        elif mutation == 'duplicate':
            e = replace(e, embeddings=(first, *e.embeddings))
        elif mutation == 'order':
            e = replace(e, embeddings=tuple(reversed(e.embeddings)))
        elif mutation == 'count':
            e = replace(e, candidate_count=0)
        elif mutation == 'counter':
            e = replace(e, evaluated_rotation_count=0)
        else:
            e = replace(e, status='proven-nonplanar')
        audit_cycle_topology_plan(problem, replace(plan, blocks=(replace(block, enumeration=e),)))


@pytest.mark.parametrize('bad', [((1, 0),), ((0, 0),), ((0, 1), (0, 1)), ((False, 1),), ((0., 1),), ((0, 64),)])
def test_graph_edges_reject_identity_index_coercion_and_invalid_records(bad):
    with pytest.raises(ValueError):
        graph.inventory_graph(4, bad)


def test_no_ideal_or_source_coordinates_in_saved_metadata_and_numeric_representation_is_strict():
    problem, plan = case()
    data = json.loads(record_bytes(plan))
    assert not {'source', 'positions', 'observations', 'ideal_position', 'starts', 'reference'} & set(data)
    assert b'ideal_position' not in record_bytes(plan)
    with pytest.raises(ValueError):
        replace(plan, rotation_limit=4096.)
    with pytest.raises(ValueError):
        replace(plan, nodes=(replace(plan.nodes[0], generated=1), *plan.nodes[1:]))
    assert digest_record(problem.source.observations) == plan.observations_digest


def test_metadata_compile_with_coordinate_engines_disabled(monkeypatch):
    import numpy as np
    import pdbfixer
    from scipy import optimize

    from dvbfixer.chemical_reconstruction import (
        construction,
        cycle_initialization,
        cycle_solver,
        template_comparison,
    )

    source, anchors = source_case('PHE')
    problem = compile_cycle_problem(source, anchors)
    def forbidden(*args, **kwargs):
        pytest.fail('S0 compilation attempted coordinates/optimization')
    for module, name in ((construction, 'propose'), (cycle_initialization, 'initialize_cycle_problem'),
        (cycle_initialization, '_make_start'), (cycle_solver, '_solve'),
        (template_comparison, 'seeded_heavy_baseline'), (np.linalg, 'solve'),
        (optimize, 'least_squares'), (pdbfixer, 'PDBFixer')):
        monkeypatch.setattr(module, name, forbidden)
    plan = compile_cycle_topology_plan(problem)
    audit_cycle_topology_plan(problem, plan)
    assert plan.status == 'planned-topology-only'


@pytest.mark.parametrize('mode', ['explicit-plane', 'mixed'])
def test_planar_authority_not_residue_name_or_coordinate_fit(mode):
    source, anchors = source_case('PHE')
    state = next(c.resolved for c in source.components if c.identity in source.targets)
    if mode == 'explicit-plane':
        g = replace(state.graph, atoms=tuple(replace(a, aromatic=False) for a in state.graph.atoms),
                    bonds=tuple(replace(b, aromatic=False) for b in state.graph.bonds))
    else:
        g = replace(state.graph, atoms=tuple(replace(a, aromatic=False) if a.name == 'CG' else a for a in state.graph.atoms))
    problem = compile_cycle_problem(mapped_graph(source, g), anchors)
    plan = compile_cycle_topology_plan(problem)
    assert plan.blocks[0].family == ('explicit-planar-group-candidate' if mode == 'explicit-plane' else 'mixed-planar-authority-unqualified')
    assert plan.status == ('planned-topology-only' if mode == 'explicit-plane' else 'unqualified')
    audit_cycle_topology_plan(problem, plan)


def test_rotation_budget_exact_boundary_and_overflow_not_nonplanarity():
    def prism(n):
        edges = {(i, i+n) for i in range(n)}
        edges |= {tuple(sorted((base+i, base+(i+1) % n))) for base in (0, n) for i in range(n)}
        return graph.GraphBlock(tuple(range(2*n)), tuple(sorted(edges)))
    accepted = graph.enumerate_plane_embeddings(prism(6))
    assert accepted.raw_rotation_count == accepted.evaluated_rotation_count == 4096
    assert accepted.status == 'plane-proof-only'
    audit_enumeration(prism(6), accepted)
    refused = graph.enumerate_plane_embeddings(prism(7))
    assert refused.status == 'rotation-budget-refused' and refused.raw_rotation_count == 16384
    assert not refused.embeddings and not refused.candidate_count_complete
    audit_enumeration(prism(7), refused)


def test_embedding_guard_counts_first_blocked_candidate_without_a_truncated_list(monkeypatch):
    from dvbfixer.chemical_reconstruction import cycle_topology_readback as readback

    _, plan = case('TRP')
    block = plan.inventory.blocks[plan.blocks[0].block_index]
    assert graph.MAX_EMBEDDINGS == readback.MAX_EMBEDDINGS == 256
    # Explicit counter-path unit injection only, not a changed production budget
    # or scientific run. TRP's three graph choices trip a two-choice test ceiling.
    monkeypatch.setattr(graph, 'MAX_EMBEDDINGS', 2)
    monkeypatch.setattr(readback, 'MAX_EMBEDDINGS', 2)
    result = graph.enumerate_plane_embeddings(block)
    assert result.status == 'embedding-budget-refused' and result.candidate_count == 3
    assert not result.embeddings and not result.candidate_count_complete
    readback.audit_enumeration(block, result)


def test_joint_candidate_budget_counts_complete_product_not_a_selected_subset():
    _, plan = case('TRP')
    # Five complete 3-choice metadata blocks imply 243 <= 256; six imply 729.
    # This tests the product admission owner, not a fabricated source graph.
    blocks = tuple(replace(plan.blocks[0], block_index=i) for i in range(6))
    assert planner._plan_status(blocks[:5])[2] == 243
    assert planner._plan_status(blocks)[0] == 'budget-refused'
    assert planner._plan_status(blocks)[2:] == (729, True)


def test_alias_inventory_not_spurious_articulation_and_no_atom_name_coercion():
    control = next(c for c in CONTROLS if c['id'] == 'spiro-five-six')
    ids = {a: i for i, a in enumerate(sorted(control['nodes']))}
    edges = tuple(sorted(tuple(sorted((ids[a], ids[b]))) for a, b in control['edges']))
    inventory = graph.inventory_graph(len(ids), edges)
    assert inventory.articulations == (ids['v0'],)
    assert len(inventory.node_blocks[ids['v0']]) == 2
    problem, plan = case('PRO', mask=('CB', 'CD'))
    target = next(iter(problem.source.targets))
    assert target.chain_id == 'a' and target.insertion_code == 'B' and target.occurrence == 2
    assert all(a.identity.component == target for a in plan.nodes)
    assert len(plan.generated_islands) == 2
