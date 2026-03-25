#!/usr/bin/env python3
"""
Print GAMG segregated and coupled matrices to a text file.

Usage:
    python print_gamg_matrices.py [DUMP_DIR] [OUTPUT_FILE]

    DUMP_DIR    defaults to GAMGVectorDiag/U
    OUTPUT_FILE defaults to gamg_matrices.txt
"""

import sys, re, os


def read_scalars(path):
    text = open(path).read().strip()
    m = re.match(r"(\d+)\s*\n?\((.+)\)", text, re.DOTALL)
    return [float(v) for v in m.group(2).split()]


def read_labels(path):
    text = open(path).read().strip()
    m = re.match(r"(\d+)\s*\n?\((.+)\)", text, re.DOTALL)
    return [int(v) for v in m.group(2).split()]


def read_vectors(path):
    text = open(path).read().strip()
    tuples = re.findall(r"\(([^()]+)\)", text)
    return [[float(x) for x in t.split()] for t in tuples]


def assemble(diag, upper, lower, uAddr, lAddr):
    n = len(diag)
    A = [[0.0]*n for _ in range(n)]
    for i in range(n):
        A[i][i] = diag[i]
    for f in range(len(upper)):
        A[lAddr[f]][uAddr[f]] += upper[f]
        A[uAddr[f]][lAddr[f]] += lower[f]
    return A


def fmt(v, w=14):
    if v == 0.0:
        return "0".center(w)
    return f"{v:{w}.6e}"


def print_matrix(f, A, title, labels=None):
    n = len(A)
    f.write(f"{title}  [{n}x{n}]\n")
    hdr = " " * 8
    for j in range(n):
        lab = labels[j] if labels else f"[{j}]"
        hdr += f"{lab:>14}"
    f.write(hdr + "\n")
    for i in range(n):
        lab = labels[i] if labels else f"[{i:4d}]"
        row = f"{lab:>7} " + "".join(fmt(A[i][j]) for j in range(n))
        f.write(row + "\n")
    f.write("\n")


def print_table(f, headers, columns):
    w = 14
    hdr = f"{'idx':>6}" + "".join(f"{h:>{w}}" for h in headers)
    f.write(hdr + "\n")
    f.write("-" * len(hdr) + "\n")
    for i in range(len(columns[0])):
        f.write(f"{i:>6}" + "".join(fmt(col[i], w) for col in columns) + "\n")
    f.write("\n")


def count_levels(d):
    n = 0
    while os.path.isdir(os.path.join(d, f"level{n}")):
        n += 1
    return n


def maxabs(A):
    return max(abs(A[i][j]) for i in range(len(A)) for j in range(len(A[0])))


def main():
    dump = sys.argv[1] if len(sys.argv) > 1 else "GAMGVectorDiag/U"
    out  = sys.argv[2] if len(sys.argv) > 2 else "gamg_matrices.txt"

    seg = os.path.join(dump, "segregated")
    cpl = os.path.join(dump, "coupled")

    cmpt_dirs = sorted(d for d in os.listdir(seg) if d.startswith("cmpt"))
    nCmpts = len(cmpt_dirs)
    nLevels = count_levels(os.path.join(seg, "cmpt0"))
    has_coupled = os.path.isdir(cpl)
    cnames = ["Ux", "Uy", "Uz"][:nCmpts]

    with open(out, "w") as f:
        f.write("=" * 80 + "\n")
        f.write(f"GAMG Matrix Report  —  {nCmpts} components, {nLevels} levels\n")
        f.write(f"Dump: {dump}   Coupled: {'yes' if has_coupled else 'no'}\n")
        f.write("=" * 80 + "\n\n")

        for lvl in range(nLevels):
            ls = f"level{lvl}"

            # Read segregated
            diag, upper, lower = [], [], []
            for c in range(nCmpts):
                p = os.path.join(seg, f"cmpt{c}", ls)
                diag.append(read_scalars(os.path.join(p, "diag")))
                upper.append(read_scalars(os.path.join(p, "upper")))
                lower.append(read_scalars(os.path.join(p, "lower")))
            uAddr = read_labels(os.path.join(seg, "cmpt0", ls, "upperAddr"))
            lAddr = read_labels(os.path.join(seg, "cmpt0", ls, "lowerAddr"))
            nCells = len(diag[0])
            nFaces = len(upper[0])

            f.write("=" * 80 + "\n")
            f.write(f"  LEVEL {lvl}    nCells={nCells}   nFaces={nFaces}\n")
            f.write("=" * 80 + "\n\n")

            # Segregated dense matrices
            for c in range(nCmpts):
                A = assemble(diag[c], upper[c], lower[c], uAddr, lAddr)
                print_matrix(f, A, f"Segregated {cnames[c]}")

            # Face addressing
            f.write("Face addressing:\n")
            f.write(f"  {'face':>6}  {'lower':>8}  {'upper':>8}\n")
            for fi in range(nFaces):
                f.write(f"  {fi:>6}  {lAddr[fi]:>8}  {uAddr[fi]:>8}\n")
            f.write("\n")

            # Raw segregated values comparison
            f.write("Diagonal per component:\n")
            hdrs = [f"diag({cn})" for cn in cnames]
            print_table(f, hdrs, diag)

            f.write("Off-diagonal per component:\n")
            hdrs, cols = [], []
            for c in range(nCmpts):
                hdrs += [f"upper({cnames[c]})", f"lower({cnames[c]})"]
                cols += [upper[c], lower[c]]
            print_table(f, hdrs, cols)

            # Coupled
            if has_coupled:
                cp = os.path.join(cpl, ls)
                dv = read_vectors(os.path.join(cp, "diagVector"))
                uc = read_scalars(os.path.join(cp, "upper"))
                lc = read_scalars(os.path.join(cp, "lower"))

                f.write("Coupled diagVector vs segregated diagonal:\n")
                xyz = ["x", "y", "z"][:nCmpts]
                hdrs = [f"cpl.{x}" for x in xyz]
                hdrs += [f"seg.{cn}" for cn in cnames]
                hdrs += [f"diff.{x}" for x in xyz]
                cols = [  [dv[i][c] for i in range(nCells)] for c in range(nCmpts)]
                cols += [ diag[c] for c in range(nCmpts)]
                cols += [ [dv[i][c] - diag[c][i] for i in range(nCells)] for c in range(nCmpts)]
                print_table(f, hdrs, cols)

                f.write("Coupled off-diag vs segregated cmpt0 off-diag:\n")
                hdrs = ["cpl.upper", "seg.upper", "diff",
                        "cpl.lower", "seg.lower", "diff"]
                cols = [uc, upper[0],
                        [uc[i] - upper[0][i] for i in range(nFaces)],
                        lc, lower[0],
                        [lc[i] - lower[0][i] for i in range(nFaces)]]
                print_table(f, hdrs, cols)

                # Coupled dense matrix per component (scalar off-diag, vector diag)
                ucAddr = read_labels(os.path.join(cp, "upperAddr"))
                lcAddr = read_labels(os.path.join(cp, "lowerAddr"))
                for c in range(nCmpts):
                    d_c = [dv[i][c] for i in range(nCells)]
                    Ac = assemble(d_c, uc, lc, ucAddr, lcAddr)
                    print_matrix(f, Ac, f"Coupled {xyz[c]}-component")

                # Block matrix view: interleaved (0x, 0y, 1x, 1y, ...)
                # Shows coupled vector diagonal + shared scalar off-diagonal
                N = nCmpts * nCells
                blk = [f"{i}{xyz[c]}" for i in range(nCells) for c in range(nCmpts)]

                # Coupled block
                Bc = [[0.0]*N for _ in range(N)]
                for i in range(nCells):
                    for c in range(nCmpts):
                        Bc[i*nCmpts+c][i*nCmpts+c] = dv[i][c]
                for fi in range(len(uc)):
                    u, l = ucAddr[fi], lcAddr[fi]
                    for c in range(nCmpts):
                        Bc[l*nCmpts+c][u*nCmpts+c] += uc[fi]
                        Bc[u*nCmpts+c][l*nCmpts+c] += lc[fi]

                f.write(f"{'~'*80}\n")
                f.write(f"  BLOCK VIEW  (cell-major: 0x, 0y, 1x, 1y, ...)\n")
                f.write(f"{'~'*80}\n\n")
                print_matrix(f, Bc, "Coupled block (vector diag, scalar off-diag)", blk)

                # Segregated block
                Bs = [[0.0]*N for _ in range(N)]
                for c in range(nCmpts):
                    for i in range(nCells):
                        Bs[i*nCmpts+c][i*nCmpts+c] = diag[c][i]
                    for fi in range(nFaces):
                        u, l = uAddr[fi], lAddr[fi]
                        Bs[l*nCmpts+c][u*nCmpts+c] += upper[c][fi]
                        Bs[u*nCmpts+c][l*nCmpts+c] += lower[c][fi]
                print_matrix(f, Bs, "Segregated block (each cmpt has own off-diag)", blk)

                # Difference
                Bd = [[Bc[i][j] - Bs[i][j] for j in range(N)] for i in range(N)]
                print_matrix(f, Bd, "Difference: Coupled - Segregated", blk)
                md = max(abs(Bd[i][j]) for i in range(N) for j in range(N))
                f.write(f"  max|diff| = {md:.6e}\n\n")

            f.write("\n")

    print(f"Written to {out}")


if __name__ == "__main__":
    main()
