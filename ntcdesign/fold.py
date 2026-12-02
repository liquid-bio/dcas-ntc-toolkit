"""Junction folding energy via RNAfold.

A spacer's own secondary structure is not the quantity of interest: what matters
is whether splicing it into the crRNA scaffold distorts the direct repeat's
hairpin. The repeat's intrinsic fold is therefore subtracted out,

    ddG = MFE(repeat + spacer) - MFE(repeat) - MFE(spacer)

and the worst of the architecture's junctions is reported. Using
MFE(repeat + spacer) directly would be dominated by the repeat and would not
discriminate between candidates.
"""
import re
import subprocess

ENERGY = re.compile(r"\(\s*(-?\d+\.\d+)\)\s*$")


def fold(sequences, temperature=37, binary="RNAfold", batch=20000):
    """MFE per sequence.

    Keyed by input order: RNAfold echoes sequences back as RNA, so the echoed
    string cannot be used as a key.
    """
    sequences = list(sequences)
    energies = {}
    for i in range(0, len(sequences), batch):
        chunk = sequences[i:i + batch]
        try:
            result = subprocess.run(
                [binary, "--noPS", "-T", str(temperature)],
                input="\n".join(chunk) + "\n",
                capture_output=True, text=True, check=True)
        except FileNotFoundError:
            raise SystemExit(
                f"{binary} not found. The junction folding gate needs "
                f"ViennaRNA:\n"
                f"  conda install -c bioconda viennarna\n"
                f"Or point tools.rnafold at it, or use a config whose "
                f"architecture.junctions is empty -- `ntc config minimal` is "
                f"one -- which skips folding entirely.")
        found = [float(m.group(1)) for line in result.stdout.splitlines()
                 if (m := ENERGY.search(line))]
        assert len(found) == len(chunk), (len(found), len(chunk))
        energies.update(zip(chunk, found))
    return energies


def fold_inputs(spacers, junctions):
    """Every sequence RNAfold needs: each spacer, each context, each repeat."""
    needed = set(spacers)
    for _label, left, right in junctions:
        needed.add(left or right)
        needed |= {(left or "") + s + (right or "") for s in spacers}
    return sorted(needed)


def worst_junction_ddg(spacer, junctions, energies):
    """-> (worst ddG, junction label). 0.0 means no junction is destabilising."""
    worst, where = 0.0, ""
    for label, left, right in junctions:
        context = (left or "") + spacer + (right or "")
        ddg = energies[context] - energies[left or right] - energies[spacer]
        if ddg < worst:
            worst, where = ddg, label
    return worst, where
