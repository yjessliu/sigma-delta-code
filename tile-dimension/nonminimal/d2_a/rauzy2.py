# Rauzy fractal pieces of a 2-letter substitution (numerical): stable projections of prefixes of the fixed point.
import numpy as np, sys
def run(sub, n=22, label=""):
    w = "1"
    while len(w) < 3_000_000:
        w = "".join(sub[c] for c in w)
    M = np.array([[sub["1"].count("1"), sub["2"].count("1")], [sub["1"].count("2"), sub["2"].count("2")]], float)
    ev, V = np.linalg.eig(M); k = np.argmin(abs(ev)); mu = ev[k]
    # stable coordinate: left eigenvector for mu (functional s with s(Mv) = mu s(v))
    evl, W = np.linalg.eig(M.T); kl = np.argmin(abs(evl)); s = W[:, kl].real
    s = s / s[0]
    c = np.array([1 if ch == "1" else 0 for ch in w]); d = 1 - c
    pos = np.cumsum(np.vstack([c, d]).T, axis=0) - np.vstack([c, d]).T  # l(prefix before letter)
    y = pos @ s
    out = {}
    for letter, mask in (("1", c == 1), ("2", d == 1)):
        ys = np.sort(y[mask]); gaps = np.diff(ys)
        span = ys[-1] - ys[0]
        big = np.sort(gaps)[::-1][:12]
        out[letter] = (ys[0], ys[-1], big / span)
    print(label, sub, "M=", M.tolist(), "mu=", mu)
    for k_, v in out.items():
        print("  letter", k_, "range [%.5f, %.5f]" % (v[0], v[1]), "largest gaps/span:", np.round(v[2], 4))
    return y, c
if __name__ == "__main__":
    for sub in [{"1": "12", "2": "1"}, {"1": "112", "2": "21"}, {"1": "121", "2": "12"}, {"1": "211", "2": "12"},
                {"1": "1121", "2": "12"}, {"1": "1112", "2": "21"}, {"1": "1211", "2": "21"}]:
        run(sub)
