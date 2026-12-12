"""Count distinct contact energies and report their spread in RT units.

For ZK the published matrix (Zhang and Kim, Figure 1) and AAindex3 differ
at helix His, strand Trp. Both versions are reported.
"""
import sys, numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import netlib as NL

iu = np.triu_indices(20)
rows = []
for name in ("MIYS990106", "BETM990101", "RRCE20"):
    rows.append((name, 210, NL.mat(name)[iu]))
for source in ("AAindex", "published"):
    values = []
    for first, second in NL.ZKID:
        matrix = NL.zk(first, second).copy()
        if (first, second) == ("H", "E") and source == "published":
            matrix[NL.AA.index("H"), NL.AA.index("W")] = -0.49
        values.extend(matrix[iu] if first == second else matrix.ravel())
    rows.append((f"ZK ({source})", len(values), np.array(values)))

print("%-24s %7s %8s %8s %8s" % ("table", "params", "mean", "SD", "IQR"))
for name, npar, v in rows:
    print("%-24s %7d %+8.3f %8.3f %8.3f"
          % (name, npar, v.mean(), v.std(), np.subtract(*np.percentile(v, [75, 25]))))
mj = rows[0][2]; zk = rows[-1][2]
print("\nZK / MJ  entries %.2fx | SD %.2fx | IQR %.2fx"
      % (rows[-1][1] / rows[0][1], zk.std() / mj.std(),
         np.subtract(*np.percentile(zk, [75, 25])) / np.subtract(*np.percentile(mj, [75, 25]))))
