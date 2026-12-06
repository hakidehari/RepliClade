"""
The settings of a pipeline run, and the two ways of supplying them.

A run needs answers to a handful of questions (which model, how many generations,
...).  Some depend on earlier results -- the suggested run length is the estimated
time to the common ancestor -- so they cannot all be asked up front.  The
pipeline therefore asks an ``Answers`` object when it needs each value:

* ``PromptAnswers`` asks the user (interactive use).
* ``ConfigAnswers`` reads them from a ``PipelineConfig`` (scripts, batch runs).
"""
from dataclasses import dataclass
from typing import Optional

from repliclade.common.repliclade_constants import (
    DEFAULT_ALPHA,
    DEFAULT_MU,
    DEFAULT_PINVAR,
    DEFAULT_RHO_DUP,
    DEFAULT_RHO_EXT,
    EVOL_MODELS,
    MIN_EXTANT,
    THETA_METHODS,
)
from repliclade.util import prompts
from repliclade.util.evol_tree import DISTANCES, TREE_METHODS
from repliclade.util.evolve import DEFAULT_KAPPA


@dataclass
class PipelineConfig:
    input: str  # FASTA file of the gene to start from
    theta_method: str = "watterson"
    mu: float = DEFAULT_MU  # substitutions per site per generation
    coalescent_model: str = "hasegawa"  # model for the ancestor inference
    # run length: give generations, or years + years_per_generation; with neither
    # the estimated time to the common ancestor is used
    generations: Optional[int] = None
    years: Optional[float] = None
    years_per_generation: Optional[float] = None
    model: str = "hasegawa"  # model for the forward simulation
    kappa: float = DEFAULT_KAPPA
    rho_dup: float = DEFAULT_RHO_DUP
    rho_ext: float = DEFAULT_RHO_EXT
    alpha: Optional[float] = DEFAULT_ALPHA  # None = no rate variation among sites
    pinvar: float = DEFAULT_PINVAR
    tree_method: str = "nj"
    tree_distance: str = "jc69"  # for nj / upgma
    min_extant: int = MIN_EXTANT

    def __post_init__(self):
        def check(value, allowed, what):
            if value not in allowed:
                raise ValueError(f"{what} must be one of {list(allowed)}, not {value!r}")

        check(self.theta_method, THETA_METHODS, "theta_method")
        check(self.coalescent_model, EVOL_MODELS, "coalescent_model")
        check(self.model, EVOL_MODELS, "model")
        check(self.tree_method, TREE_METHODS, "tree_method")
        check(self.tree_distance, DISTANCES, "tree_distance")
        if self.mu <= 0:
            raise ValueError("mu must be positive")
        if self.rho_dup < 0 or self.rho_ext < 0:
            raise ValueError("rho_dup and rho_ext must be non-negative")
        if self.min_extant < 1:
            raise ValueError("min_extant must be at least 1")
        if self.generations is not None and self.generations < 1:
            raise ValueError("generations must be at least 1")
        if (self.years is None) != (self.years_per_generation is None):
            raise ValueError("give both years and years_per_generation, or neither")
        if self.years is not None and self.generations is not None:
            raise ValueError("give either generations or years, not both")
        if self.years is not None and (self.years <= 0 or self.years_per_generation <= 0):
            raise ValueError("years and years_per_generation must be positive")


class Answers:
    """Source of the values the pipeline needs (see module docstring)."""

    def input_file(self):
        raise NotImplementedError

    def theta_method(self):
        raise NotImplementedError

    def mutation_rate(self, default):
        raise NotImplementedError

    def coalescent_model(self):
        raise NotImplementedError

    def generations(self, coalescence_time):
        raise NotImplementedError

    def simulation_model(self):
        raise NotImplementedError

    def kappa(self):
        return DEFAULT_KAPPA

    def event_rates(self, mu, generations):
        raise NotImplementedError

    def rate_variation(self):
        raise NotImplementedError

    def tree_method(self):
        raise NotImplementedError

    def tree_distance(self):
        return "jc69"


class PromptAnswers(Answers):
    """Asks the user."""

    def input_file(self):
        return prompts.file_prompt()

    def theta_method(self):
        return prompts.prompt_theta_method()

    def mutation_rate(self, default):
        return prompts.prompt_mutation_rate(default)

    def coalescent_model(self):
        print("Please select an evolutionary model for the coalescent simulation.\n")
        return prompts.prompt_model()

    def generations(self, coalescence_time):
        return prompts.prompt_time(coalescence_time)

    def simulation_model(self):
        return prompts.prompt_model()

    def event_rates(self, mu, generations):
        return prompts.prompt_event_rates(mu, generations)

    def rate_variation(self):
        return prompts.prompt_rate_variation()

    def tree_method(self):
        return prompts.prompt_tree_method()


class ConfigAnswers(Answers):
    """Reads everything from a PipelineConfig."""

    def __init__(self, config):
        self.config = config

    def input_file(self):
        return self.config.input

    def theta_method(self):
        return self.config.theta_method

    def mutation_rate(self, default):
        return self.config.mu

    def coalescent_model(self):
        return self.config.coalescent_model

    def generations(self, coalescence_time):
        c = self.config
        if c.generations is not None:
            return c.generations
        if c.years is not None:
            return max(1, round(c.years / c.years_per_generation))
        return max(1, round(coalescence_time))

    def simulation_model(self):
        return self.config.model

    def kappa(self):
        return self.config.kappa

    def event_rates(self, mu, generations):
        return self.config.rho_dup, self.config.rho_ext

    def rate_variation(self):
        return self.config.alpha, self.config.pinvar

    def tree_method(self):
        return self.config.tree_method

    def tree_distance(self):
        return self.config.tree_distance
