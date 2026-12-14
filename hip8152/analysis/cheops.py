from ground import *


def parse(b):
    i = 0

    def var():
        nonlocal i
        z = 0
        off = 0
        while True:
            a = b[i]
            i += 1
            z += (a & 127) << off
            off += 7
            if a < 128:
                return z

    a = {}
    while i < len(b):
        key = var()
        typ = key % 8
        if typ == 0:
            v = var()
        else:
            n = var() if typ == 2 else {1: 8, 5: 4}[typ]
            v = b[i : i + n]
            i += n
        a.setdefault(key // 8, []).append(v)
    return a


def visits():
    fields = [parse(x) for x in parse(Path("raw/hipcheops").read_bytes())[1]]
    d = {}
    for a in fields:
        k = a[1][0].decode()
        if k in ["date_mjd_start", "date_mjd_end", "bjd_start", "bjd_end"]:
            d[k] = np.frombuffer(a[8][0], dtype="<f8")
        if k == "file_key":
            d[k] = [z.decode() for z in a[11]]
    return pd.DataFrame(d)


if __name__ == "__main__":
    a = visits()
    for k, (p, e, h) in hip.items():
        for j in ("start", "end"):
            a[k + j] = phase(a["bjd_" + j] - 2457000, p, e)
    print(a.round(3).to_string(index=False))
