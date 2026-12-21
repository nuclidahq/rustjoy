"""examples/parah-leapr/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from rustjoy import ScatteringLaw, ScatteringTemperature, scattering_law

from example_tools import EXAMPLES, check, text, join


def parah_law() -> ScatteringLaw:
    """The LEAPR input of examples/parah-leapr (the numbers are read from
    the deck)."""
    lines = (EXAMPLES / "parah-leapr" / "input").read_text().splitlines()
    start = [line.strip() for line in lines].index("59 105/") + 1
    first = next(i for i, line in enumerate(lines) if line.lstrip().startswith("' para-h"))
    tokens = iter(" ".join(lines[start:first]).replace("/", " / ").split())

    def values(n: int) -> list[float]:
        v = [float(next(tokens)) for _ in range(n)]
        assert next(tokens) == "/"
        return v

    alpha, beta = values(59), values(105)
    assert values(1) == [20] and values(2) == [0.00025, 48]
    rho = values(48)
    assert values(3) == [0.025, 40, 0.475] and values(1) == [0] and values(2) == [301, 0.05]
    ska = values(301)
    comments = []
    for line in lines[first:]:
        if line.strip() == "/":
            break
        comments.append(line.strip()[1:-2])
    t = ScatteringTemperature(temperature=20.0, spectrum_interval=0.00025, spectrum=rho, translational_weight=0.025,
                              diffusion_constant=40.0, continuous_weight=0.475, kappa_interval=0.05,
                              structure_factor=ska)
    return ScatteringLaw(mat=2, za=1001.0, mass_ratio=0.99917, free_cross_section=20.478, atoms=2, alpha=alpha,
                         beta=beta, temperatures=[t], title="para hydrogen at 20k", min_value=2e-38,
                         cold_hydrogen=2, listing_level=2, comments=comments)


def test_parah_leapr() -> None:
    law = scattering_law(parah_law())
    check("parah-leapr", {"tape20": text(law)})
