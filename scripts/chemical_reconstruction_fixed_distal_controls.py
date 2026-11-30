"""Private metadata-only fixed-CD PRO adapter; no coordinate constructor."""
from __future__ import annotations

from scripts.chemical_reconstruction_all20_controls import FFBONDED, load_parent

from dvbfixer.chemical_reconstruction.contracts import digest_record
from dvbfixer.chemical_reconstruction.incoming_source import (
    audit_incoming_source,
    bind_incoming_source,
)
from dvbfixer.chemical_reconstruction.incoming_type import candidate_family, prove_incoming_type
from dvbfixer.chemical_reconstruction.planar_port import (
    fixed_distal_planar_port_constraints,
    load_planar_port_authority,
)
from dvbfixer.chemical_reconstruction.type_proven_port import TypeProvenPlanarPortDeclaration
from dvbfixer.domain.structure_identity import ExactAtomRef


def prepare_fixed_pro_port(preparation, authority, probe, catalog):
    """Use original source/type owners and retain the exact five fixed port terms."""
    source = bind_incoming_source(preparation, probe, authority)
    proof = prove_incoming_type(probe.request, source, catalog, load_parent(candidate_family(source.residue_name, catalog)[0]))
    if audit_incoming_source(preparation, probe, authority, source):
        raise ValueError('fixed-distal-independent-incoming-byte-admission')
    parameters = load_planar_port_authority(FFBONDED)
    types = {r[0]: r[1] for s in catalog.states if s.name == 'PRO' for r in s.atoms}
    n, ca, cd = (ExactAtomRef(authority.identity, a) for a in ('N', 'CA', 'CD'))
    declaration = TypeProvenPlanarPortDeclaration(source.incoming, n, ca, cd,
        (proof.atom_type, types['N'], types['CA'], types['CD']), authority.digest, parameters.digest, incoming_proof=proof)
    extra = fixed_distal_planar_port_constraints(probe.request, authority, declaration, parameters)
    evidence = {'original_source_sha256': preparation.original_sha256, 'prepared_source_sha256': preparation.prepared_sha256,
        'preparation_digest': preparation.digest, 'probe_digest': digest_record(probe),
        'source_request_digest': probe.request.digest, 'port_declaration': declaration, 'port_parameters': parameters,
        'port_mode': 'source-proven-fixed-distal-v1'}
    return extra, evidence
