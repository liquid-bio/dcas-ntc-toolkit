"""Junction folding energy via RNAfold.

A spacer's own secondary structure is not the quantity of interest: what matters
is whether splicing it into the crRNA scaffold distorts the direct repeat's
hairpin. The DR's intrinsic fold is therefore subtracted out,

    ddG = MFE(DR + spacer) - MFE(DR) - MFE(spacer)

and the worst of the architecture's junctions is reported. Using MFE(DR+spacer)
directly would be dominated by the DR and would not discriminate between
candidates.
"""
import re
import subprocess

ENERGY = re.compile(r"\(\s*(-?\d+\.\d+)\)\s*$")


def fold(seqs, temperature=37, binary="RNAfold", batch=20000):
    """MFE per sequence. Keyed by input order: RNAfold echoes sequences back as
    RNA, so the echoed string cannot be used as a key."""
    seqs = list(seqs)
    out = {}
    for i in range(0, len(seqs), batch):
        chunk = seqs[i:i + batch]
        p = subprocess.run([binary, "--noPS", "-T", str(temperature)],
                           input="\n".join(chunk) + "\n",
                           capture_output=True, text=True, check=True)
        e = [float(m.group(1)) for line in p.stdout.splitlines()
             if (m := ENERGY.search(line))]
        assert len(e) == len(chunk), (len(e), len(chunk))
        out.update(zip(chunk, e))
    return out


def contexts(spacers, junctions):
    """Every sequence RNAfold needs: each spacer, each junction context, each DR."""
    need = set(spacers)
    for _, left, right in junctions:
        need.add(left or right)
        need |= {(left or "") + s + (right or "") for s in spacers}
    return sorted(need)


def worst_ddg(spacer, junctions, mfe):
    """-> (worst ddG, junction label). 0.0 means no junction is destabilising."""
    worst, where = 0.0, ""
    for label, left, right in junctions:
        ctx = (left or "") + spacer + (right or "")
        ddg = mfe[ctx] - mfe[left or right] - mfe[spacer]
        if ddg < worst:
            worst, where = ddg, label
    return worst, where
