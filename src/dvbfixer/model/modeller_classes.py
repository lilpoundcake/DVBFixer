"""Importable MODELLER subclasses for serial and spawned workers.

Import only inside MODELLER execution: help and other backends need no license.
"""

from modeller import Selection
from modeller.automodel import AutoModel, LoopModel

from dvbfixer.model.modeller_run import ModellerTimingMixin, _add_chirality_restraints


class TimedAutoModel(ModellerTimingMixin, AutoModel):
    pass


class TimedLoopModel(ModellerTimingMixin, LoopModel):
    pass


class ChiralLoopModel(TimedLoopModel):
    """Protect N–CA–C–CB stereochemistry throughout initial optimization."""

    verbose_restraints = False

    def special_restraints(self, aln):
        super().special_restraints(aln)
        _add_chirality_restraints(self, verbose=self.verbose_restraints)


class PinnedLoopModel(ChiralLoopModel):
    """Limit loop MD to gaps. Initial CG must relax all atoms to resolve
    close contacts before downstream bond inference.
    """

    def select_loop_atoms(self):
        aln = self.read_alignment()
        loops = self.loops(aln, minlength=1, maxlength=9999,
                           insertion_ext=0, deletion_ext=0, include_termini=True)
        sel = Selection(loops).only_std_residues()
        return sel if len(sel) > 0 else Selection(self)
