"""Run the three independent parts and combine exact rational intervals."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


def run():
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled.")
    root = Path(__file__).resolve().parent
    cuts, sectors, moments = [run_path(str(root / (name+".py")))
                              for name in ("cutoff", "sectors", "moments")]
    for key in ("P", "E", "H"):
        assert cuts[key] == moments[key]
    for colors in cuts["H"].values():
        for route in cuts["ORDERS"]:
            assert cuts["color_trace"](colors, route) == moments["trace"](colors, route)
    sectors["verify"]()
    limits = moments["verify"]()
    errors = cuts["verify"]()
    print("Primary coefficient, normalized by 128 pi^2:")
    lo, hi = limits["double"]
    assert lo < hi <= -F(121,20)
    print("  Limit", cuts["outward"](lo,hi,14))
    for R in (16,32):
        a,b = errors["double",R]
        left, right = lo-b, hi-a
        assert hi < left < right < 0
        assert right-left < F(1,10**13)
        print(f"  rho={R}", cuts["outward"](left,right,14))
    print("PASS. Checks apply to the expanded scalar-antighost rules.")


if __name__ == "__main__":
    run()
