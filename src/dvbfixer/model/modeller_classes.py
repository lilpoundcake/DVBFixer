"""Importable MODELLER subclasses for serial and spawned workers.

Import only inside MODELLER execution: help and other backends need no license.
"""

from copy import deepcopy
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

from modeller import Selection
from modeller.automodel import AutoModel, LoopModel

from dvbfixer.model.modeller_run import ModellerTimingMixin, _add_chirality_restraints


class TimedAutoModel(ModellerTimingMixin, AutoModel):
    pass


class TimedLoopModel(ModellerTimingMixin, LoopModel):
    def multiple_models(self, atmsel):
        job = self.parallel_job
        if job is None or self.ending_model <= self.starting_model or (
            self.loop.ending_model - self.loop.starting_model + 1 >= job.workers
        ):
            return super().multiple_models(atmsel)

        # With fewer variants than slots, combine independent loop batches.
        # MODELLER 10.8 overwrites the same .lrsr before each starting model.
        with TemporaryDirectory(dir=".") as scratch:
            job.loop_scratch = Path(scratch)
            try:
                super().multiple_models(atmsel)
                if job.pending:
                    raise RuntimeError("MODELLER did not visit the final starting model")
            finally:
                job.pending.clear()
                del job.loop_scratch

    def parallel_loop_models(self, atmsel, ini_model, num, sched):
        job = self.parallel_job
        if not hasattr(job, "loop_scratch"):
            return super().parallel_loop_models(atmsel, ini_model, num, sched)
        from modeller.automodel.parallel import LoopTask

        last = next(row["num"] for row in reversed(self.outputs) if row["failure"] is None)
        # Copy as one object graph: the selection must point to this model.
        model, selection, schedule = deepcopy((self, atmsel, sched))
        model.csrfile = str(job.loop_scratch / f"{num}.lrsr")
        copyfile(self.csrfile, model.csrfile)
        for variant in range(self.loop.starting_model, self.loop.ending_model + 1):
            job.queue_task(LoopTask(model, selection, ini_model, num, variant, schedule))
            if len(job.pending) == job.workers:
                self.loop.outputs.extend(job.run_all_tasks())
        if num == last:
            self.loop.outputs.extend(job.run_all_tasks())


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
