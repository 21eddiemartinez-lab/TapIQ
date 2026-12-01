#!/usr/bin/env python3
import math

def pk_eff(I, p0, A, B, C, D):
    s = math.sqrt(I)
    return p0 + A*(s/(1+s)) + B*I + C*I*I + D*(I**3)

def main():
    try:
        I = float(input("Ionic strength (M): ").strip())
    except:
        print("Invalid input.")
        return

    infile = "parameter_file.dat"
    oligofile = "oligomerization_constant.dat"
    outfile = f"logK_I_{I}.dat"

    out = []

    try:
        with open(oligofile, "r") as f:
            for line in f:
                out.append(line.rstrip())
        out.append("")
    except FileNotFoundError:
        print("Warning: oligomerization.dat not found.")

    for line in open(infile):
        t = line.strip().split()
        if len(t) < 10 or t[0].startswith("#"):
            continue

        sys, trans, step_s, *rest = t
        try:
            step = int(step_s)
        except:
            continue
        if step < 1:
            continue

        params = rest[-7:]
        react = rest[:-7]

        try:
            Imin, Imax, p0, A, B, C, D = map(float, params)
        except:
            continue
        if not (Imin <= I <= Imax):
            continue

        pK = pk_eff(I, p0, A, B, C, D)
        if not math.isfinite(pK):
            continue

        out.append(" ".join(react))
        out.append(f"    log_k    {-pK:.5f}")
        out.append("")

    if out:
        with open(outfile, "w") as f:
            f.write("\n".join(out))
        print("Wrote", outfile)
    else:
        print("No valid entries.")

if __name__ == "__main__":
    main()

