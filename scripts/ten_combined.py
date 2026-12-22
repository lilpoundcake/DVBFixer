"""Use the optimized objective only inside refinement, keeping grid math frozen."""

from types import SimpleNamespace

from scripts import ccd_fast, ten_grid, ten_kernel


def build(objective):
    local = SimpleNamespace(**vars(ccd_fast.light))
    local.optimize = ccd_fast._bind(local.optimize, objective=objective)
    fast = SimpleNamespace(**vars(ccd_fast))
    fast.search = ccd_fast._bind(ccd_fast.search, light=local)
    return ccd_fast._bind(ten_grid.search, fast=fast)


search = build(ten_kernel.objective)
