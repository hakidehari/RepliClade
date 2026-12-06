"""The real interactive prompts, driven through input()."""
import builtins

import pytest

from repliclade.util import prompts


@pytest.fixture
def typed(monkeypatch):
    """typed("a", "b") makes successive input() calls return a, b; returns the prompts shown."""

    def install(*answers):
        queue, shown = list(answers), []

        def fake_input(message=""):
            shown.append(message)
            if not queue:
                raise AssertionError(f"unexpected extra prompt: {message!r}")
            return queue.pop(0)

        monkeypatch.setattr(builtins, "input", fake_input)
        return shown

    return install


def test_choice_prompts_retry_until_valid(typed):
    shown = typed("nonsense", "  KIMURA ")
    assert prompts.prompt_model() == "kimura"
    assert len(shown) == 2 and shown[1].startswith("Invalid input")
    typed("bad", "faywu")
    assert prompts.prompt_theta_method() == "faywu"
    typed("x", "ML")
    assert prompts.prompt_tree_method() == "ml"


def test_mutation_rate(typed):
    typed("n")
    assert prompts.prompt_mutation_rate(1e-5) == 1e-5
    typed("y", "abc", "-1", "0", "2e-6")
    assert prompts.prompt_mutation_rate(1e-5) == 2e-6


def test_run_length_in_generations_default_and_validation(typed):
    typed("n", "")
    assert prompts.prompt_time(4766.04) == 4766
    typed("n", "abc", "0", "-5", "1200")
    assert prompts.prompt_time(4766.04) == 1200
    typed("n", "")
    assert prompts.prompt_time(0.2) == 1  # never zero


def test_run_length_in_years_uses_years_per_generation(typed):
    """Regression: the old prompt divided the time in generations by years/generation."""
    typed("y", "1000000", "25")
    assert prompts.prompt_time(4766.0) == 40000
    typed("y", "-3", "100", "0", "10")
    assert prompts.prompt_time(1.0) == 10


def test_event_rates(typed, capsys):
    typed("y")
    assert prompts.prompt_event_rates(1e-5, 1000) == (1.0, 1.0)
    typed("n", "abc", "-2", "3", "0.5")
    assert prompts.prompt_event_rates(1e-5, 1000) == (3.0, 0.5)
    typed("n", "5", "1")  # fast net growth triggers the warning
    prompts.prompt_event_rates(1e-3, 10000)
    assert "WARNING" in capsys.readouterr().out


def test_rate_variation(typed):
    typed("n")
    assert prompts.prompt_rate_variation() == (None, 0.0)
    typed("y", "y")
    assert prompts.prompt_rate_variation() == (0.5, 0.0)
    typed("y", "n", "0", "0.3", "1", "0.2")
    assert prompts.prompt_rate_variation() == (0.3, 0.2)


def test_file_prompt_strips_whitespace(typed):
    typed("  AGP.fasta ")
    assert prompts.file_prompt() == "AGP.fasta"
