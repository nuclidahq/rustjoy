"""examples/photon-gaminr/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from rustjoy import Library, PhotonGroupAverage, Reconstruct, njoy

from example_tools import EXAMPLES, Mode, check, direct_text, tape, text, join


def test_photon_gaminr() -> None:
    """The deck does two materials in each module run. An operation does one
    material, so the test joins the tapes of the two materials.

    GAMINR is the exception. NJOY keeps some local values (``gtflx``,
    ``gpanel``, ``gtff``) from one material to the next in a run, so the
    U-92 incoherent (MT504) values of the deck depend on the H-1 run before
    them (by about 0.4%). The port does the same. So the test has two links:
    the ``njoy.gaminr`` function with the two materials gives the NJOY2016
    tape33 (and DTFR on it gives tape34 and tape36), and each operation gives the
    same tape as ``njoy.gaminr`` with that material alone. The one word that
    is not the same is the title word of MF1/MT451: NJOY writes leftover
    memory bytes there; the operation writes zero.
    """
    lib = Library.from_file(EXAMPLES / "photon-gaminr" / "tape30")
    form_factors = Library.from_file(EXAMPLES / "photon-gaminr" / "tape32")
    label = "pendf tape for photon interaction cross sections from dlc7e"
    title = "12 group photon interaction library"
    pendf = []
    for mat, card in ((1, "1-hydrogen"), (92, "92-uranium")):
        p = lib[mat] | Reconstruct(label=label, description=[card])
        g = p | PhotonGroupAverage(groups="lanl-12", legendre_order=4, form_factors=form_factors[mat], title=title)
        alone = njoy.gaminr(form_factors[mat].tape, p.tape, materials=[mat], igg=3, iwt=3, lord=4, title=title,
                            output="text").to_bytes().splitlines(keepends=True)
        alone[3] = b" 0.000000+0" + alone[3][11:]
        assert text(g) == b"".join(alone)
        def reconr(mode: Mode, mat: int = mat, card: str = card) -> njoy.Tape:
            return njoy.reconr(lib[mat].tape, mat=mat, err=0.001, label=label, cards=[card], output=mode)

        pendf.append(direct_text(p, reconr))
    t31 = njoy.Tape.from_bytes(join(pendf))
    t33 = njoy.gaminr(form_factors.tape, t31, materials=[1, 92], igg=3, iwt=3, lord=4, title=title, output="text")
    t34, t36 = njoy.dtfr(t33, t31, materials=[("h", 1, 1, 0.0), ("u", 92, 1, 0.0)], iprint=1, ifilm=1, nlmax=5, ng=12,
                         iptotl=4, ipingp=5, itabl=16, edit_names=["pheat"], edits=[(1, 621, 1)], plot=True)
    check("photon-gaminr", {"tape31": t31.to_bytes(), "tape33": text(t33), "tape34": text(t34),
                            "tape36": text(t36)})
