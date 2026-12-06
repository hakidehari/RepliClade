"""All interactive questions.  Each ``prompt_*`` returns validated values."""
from repliclade.common.repliclade_constants import (
    DEFAULT_ALPHA,
    DEFAULT_PINVAR,
    DEFAULT_RHO_DUP,
    DEFAULT_RHO_EXT,
    EVOL_MODELS,
    THETA_METHODS,
)


# ---------------------------------------------------------------- helpers


def _ask_choice(message, choices, retry="Invalid input.  "):
    answer = input(message).strip().lower()
    while answer not in choices:
        answer = input(retry + message).strip().lower()
    return answer


def _ask_yes_no(message):
    return _ask_choice(f"{message} Please enter y or n: ", ["y", "n"]) == "y"


def _ask_number(message, cast=float, minimum=None, strictly_above=False, below=None):
    """Asks until the answer parses with ``cast`` and satisfies the bounds."""
    while True:
        try:
            value = cast(input(message).strip())
        except ValueError:
            print(f"Invalid input.  Please enter a valid {cast.__name__}.")
            continue
        if minimum is not None and (
            value <= minimum if strictly_above else value < minimum
        ):
            bound = "above" if strictly_above else "at least"
            print(f"Invalid input.  The value must be {bound} {minimum}.")
            continue
        if below is not None and value >= below:
            print(f"Invalid input.  The value must be below {below}.")
            continue
        return value


# ----------------------------------------------------------------- prompts


def file_prompt():
    """Prompts file name from the user"""
    return input("Please specify the name of the file: ").strip()


def prompt_model():
    """Prompts the Evolutionary Model to use from the user"""
    for model in EVOL_MODELS:
        print(model)
    return _ask_choice(
        "Please specify the evolutionary model you would like to use from the ones given above: ",
        EVOL_MODELS,
    )


def prompt_theta_method():
    """Prompts for the estimator of theta (population-scaled variation)"""
    return _ask_choice(
        "Please enter a choice of method for estimation of θ (variation)\n"
        "You can choose either the Watterson Method (watterson)(Watterson 1975) "
        "or the Fay and Wu Method (faywu)(Fay and Wu 2000): ",
        THETA_METHODS,
    )


def prompt_mutation_rate(default):
    """
    Prompts for the substitution rate mu (per site per generation), used to
    convert theta = 4*Ne*mu into an effective population size.  Returns the
    default if the user declines.
    """
    if not _ask_yes_no(
        f"The default mutation rate is {default} per site per generation.  "
        "Would you like to enter your own?"
    ):
        return default
    return _ask_number(
        "Please enter a value for the mutation rate: ", minimum=0, strictly_above=True
    )


def prompt_time(coalescence_time):
    """
    Prompts for the length of the simulation in generations.  The user can give
    generations directly (Enter accepts the estimated time to the common
    ancestor) or a time in years together with the years per generation.
    """
    default = max(1, round(coalescence_time))
    print(
        f"We have estimated earlier that the total ancestor coalescence time is "
        f"{coalescence_time:.6g} generations."
    )
    if _ask_yes_no(
        "Would you like to give the run length in years (and the years per "
        "generation) instead of in generations?"
    ):
        years = _ask_number(
            "Length of the simulation in years: ", minimum=0, strictly_above=True
        )
        per_gen = _ask_number(
            "Years per generation for this sequence: ", minimum=0, strictly_above=True
        )
        generations = max(1, round(years / per_gen))
        print(f"The simulation will run for {generations} generations")
        return generations
    while True:
        text = input(
            f"Please specify the amount of generations to run the simulation for "
            f"[Enter for {default}]: "
        ).strip()
        if not text:
            return default
        try:
            generations = int(text)
        except ValueError:
            print("Invalid input.  Please enter a whole number of generations.")
            continue
        if generations >= 1:
            return generations
        print("Invalid input.  The simulation needs at least one generation.")


def prompt_event_rates(mu, generations):
    """
    Prompts for the duplication and extinction rates.  Rates are given as
    multiples (rho) of the substitution rate mu so they stay proportional to
    it however much time is compressed.  Returns (rho_dup, rho_ext).
    """
    rho_dup, rho_ext = DEFAULT_RHO_DUP, DEFAULT_RHO_EXT

    def describe(rd, re):
        print(
            f"  duplication rate = {rd} x mu = {rd * mu:.3g} per lineage per generation"
            f" (~{rd * mu * generations:.2g} events per lineage over {generations} generations)"
        )
        print(
            f"  extinction rate  = {re} x mu = {re * mu:.3g} per lineage per generation"
            f" (~{re * mu * generations:.2g} events per lineage over {generations} generations)"
        )
        growth = (rd - re) * mu * generations
        if growth > 8:
            print(
                f"  WARNING: net growth is about e^{growth:.0f}-fold; the simulation "
                "will be stopped if the family becomes too large."
            )

    print(
        f"Expected substitutions per site over the run: {mu * generations:.3g} "
        "(real gene families typically span ~0.1-0.5)"
    )
    print("Duplication and extinction rates (as multiples of the mutation rate mu):")
    describe(rho_dup, rho_ext)
    if not _ask_yes_no("Use these rates?"):
        rho_dup = _ask_number("Duplication rate as a multiple of mu: ", minimum=0)
        rho_ext = _ask_number("Extinction rate as a multiple of mu: ", minimum=0)
        describe(rho_dup, rho_ext)
    return rho_dup, rho_ext


def prompt_rate_variation():
    """
    Prompts for among-site rate variation.  Returns (alpha, pinvar); alpha is
    None when every site should evolve at the same rate.
    """
    print(
        "Real genes evolve at different rates at different sites (Yang 1994): "
        "some sites are nearly invariant, others change often."
    )
    if not _ask_yes_no(
        f"Model this with a gamma distribution (default shape {DEFAULT_ALPHA})?"
    ):
        return None, 0.0
    if _ask_yes_no("Use the default settings?"):
        return DEFAULT_ALPHA, DEFAULT_PINVAR
    alpha = _ask_number(
        "Gamma shape alpha (smaller = more variation): ", minimum=0, strictly_above=True
    )
    pinvar = _ask_number("Proportion of invariant sites (0 to <1): ", minimum=0, below=1)
    return alpha, pinvar


def prompt_tree_method():
    """Prompts for the tree-building method used on the simulated sequences."""
    from repliclade.util.evol_tree import TREE_METHODS

    print("How would you like to build the phylogenetic tree of the simulation?")
    return _ask_choice(
        "You can select nj=neighbor joining, upgma=UPGMA, parsimony=Maximum "
        "Parsimony, ml=Maximum Likelihood: ",
        TREE_METHODS,
    )
