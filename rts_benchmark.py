# -*- coding: utf-8 -*-
"""
rts_benchmark.py — перевірка моделі на однозонній IEEE RTS-96 (стаття 1, розділ 4).

Що робить:
  1) читає дані RTS: схему, блоки й навантаження вузлів — з файла MATPOWER case24_ieee_rts.m;
     інтенсивності відмов і тривалості ремонту гілок — з RTS-GMLC (зона 1, ті самі 38 гілок);
     графік навантаження — таблиці 2–4 RTS-96 (тижневі, добові, годинні відсотки), 8736 год;
  2) будує граф за процедурою п. 2 тим самим ядром graphmodel.Model: кожен блок — окрема
     вершина-джерело, кожен вузол із навантаженням — пара «підстанція – споживач»;
  3) виконує формальні перевірки (умови коректності, мости, паралельні кола) і порівнює
     з простим графом вузлів;
  4) рахує показники «лише генерація» трьома способами:
       а) точно — згорткою таблиці ймовірностей вимкненої потужності;
       б) послідовним статистичним моделюванням станів вершин-джерел графа;
       в) порівнює з опублікованими значеннями.

Запуск:  python3 rts_benchmark.py ШЛЯХ_ДО_ДАНИХ [РОКІВ_МК]
"""
import sys, re, csv, json, math, time, os
import numpy as np
import graphmodel as gm

# ---------------------------------------------------------------- графік навантаження (RTS-96, табл. 2–4)
WEEK = [86.2, 90.0, 87.8, 83.4, 88.0, 84.1, 83.2, 80.6, 74.0, 73.7, 71.5, 72.7, 70.4, 75.0, 72.1, 80.0, 75.4, 83.7,
        87.0, 88.0, 85.6, 81.1, 90.0, 88.7, 89.6, 86.1, 75.5, 81.6, 80.1, 88.0, 72.2, 77.6, 80.0, 72.9, 72.6, 70.5,
        78.0, 69.5, 72.4, 72.4, 74.3, 74.4, 80.0, 88.1, 88.5, 90.9, 94.0, 89.0, 94.2, 97.0, 100.0, 95.2]
DAY = [93, 100, 98, 96, 94, 77, 75]                      # понеділок … неділя
#        зима(1–8, 44–52)   літо(18–30)     весна/осінь(9–17, 31–43);  у кожній парі: будень, вихідний
HOUR = [(67, 78, 64, 74, 63, 75), (63, 72, 60, 70, 62, 73), (60, 68, 58, 66, 60, 69), (59, 66, 56, 65, 58, 66),
        (59, 64, 56, 64, 59, 65), (60, 65, 58, 62, 65, 65), (74, 66, 64, 62, 72, 68), (86, 70, 76, 66, 85, 74),
        (95, 80, 87, 81, 95, 83), (96, 88, 95, 86, 99, 89), (96, 90, 99, 91, 100, 92), (95, 91, 100, 93, 99, 94),
        (95, 90, 99, 93, 93, 91), (95, 88, 100, 92, 92, 90), (93, 87, 100, 91, 90, 90), (94, 87, 97, 91, 88, 86),
        (99, 91, 96, 92, 90, 85), (100, 100, 96, 94, 92, 88), (100, 99, 93, 95, 96, 92), (96, 97, 92, 95, 98, 100),
        (91, 94, 92, 100, 96, 97), (83, 92, 93, 93, 90, 95), (73, 87, 87, 88, 80, 90), (63, 81, 72, 80, 70, 85)]
# параметри блоків: FOR, MTTF, MTTR (год) за класом блока
UNIT = {"U12": (2940, 60), "U20": (450, 50), "U50": (1980, 20), "U76": (1960, 40), "U100": (1200, 50),
        "U155": (960, 40), "U197": (950, 50), "U350": (1150, 100), "U400": (1100, 150)}
# опубліковані значення для генерувальної системи RTS (пік 2850 МВт, 3405 МВт, 8736 год)
PUBLISHED = dict(LOLE_days=1.36886, LOLH_hours=9.39418, EUE_MWh=1176.0)


def season(week):            # week: 1..52
    if week <= 8 or week >= 44: return 0
    if 18 <= week <= 30: return 1
    return 2


def load_curve(peak):
    """8736 годинних значень навантаження, МВт."""
    out = np.empty(52 * 7 * 24)
    k = 0
    for w in range(52):
        s = season(w + 1)
        for d in range(7):
            col = 2 * s + (1 if d >= 5 else 0)
            for h in range(24):
                out[k] = peak * WEEK[w] / 100.0 * DAY[d] / 100.0 * HOUR[h][col] / 100.0
                k += 1
    return out


# ---------------------------------------------------------------- читання даних
def read_matpower(path):
    txt = open(path, encoding="utf-8").read()

    def block(name):
        body = txt[txt.index(f"mpc.{name} = ["):]
        body = body[body.index("[") + 1:body.index("];")]
        rows = []
        for line in body.strip().split("\n"):
            code = line.split("%")[-1].strip() if "%" in line else ""
            nums = [float(x) for x in re.split(r"\s+", line.split(";")[0].strip()) if x]
            if nums: rows.append((nums, code))
        return rows
    buses = [dict(id=int(r[0]), Pd=r[2], kV=int(r[9])) for r, _ in block("bus")]
    gens = [dict(bus=int(r[0]), Pmax=r[8], code=c) for r, c in block("gen") if r[8] > 0]
    branches = [dict(a=int(r[0]), b=int(r[1]), x=r[3], rate=r[5], ratio=r[8]) for r, _ in block("branch")]
    return buses, gens, branches


def read_outage(path):
    rows = [r for r in csv.DictReader(open(path, encoding="utf-8"))
            if r["UID"].startswith("A") and r["From Bus"].startswith("1") and r["To Bus"].startswith("1")]
    return [dict(a=int(r["From Bus"]) - 100, b=int(r["To Bus"]) - 100, nu=float(r["Perm OutRate"]),
                 r=float(r["Duration"]), km=float(r["Length"]) * 1.609344, x=float(r["X"]),
                 rate=float(r["Cont Rating"])) for r in rows]


# ---------------------------------------------------------------- конфігурація графа
def rts_config(buses, gens, branches, outage):
    assert len(branches) == len(outage) == 38
    V, L = [], []
    kv = {b["id"]: b["kV"] for b in buses}
    for b in buses:
        V.append(dict(id=f"s{b['id']}", type="S", U=[b["kV"]], x=0, y=0, note=""))
    for k, g in enumerate(gens, 1):
        V.append(dict(id=f"g{k}", type="G", U=[kv[g["bus"]]], kind=g["code"], Pinst=g["Pmax"], Pmin=0,
                      Pmax=g["Pmax"], mode="const", hours=[], x=0, y=0, note=f"вузол {g['bus']}"))
    for b in buses:
        if b["Pd"] > 0:
            V.append(dict(id=f"c{b['id']}", type="L", U=[b["kV"]], Pn=b["Pd"], cat="III", mode="const", w=1.0,
                          hours=[], x=0, y=0, note=""))
    over = {}
    n = 0
    for br, o in zip(branches, outage):
        assert (br["a"], br["b"]) == (o["a"], o["b"]), (br, o)
        n += 1; lid = f"l{n}"
        is_tr = br["ratio"] != 0
        L.append(dict(id=lid, kind="Т" if is_tr else "Л", a=f"s{br['a']}", b=f"s{br['b']}",
                      U=max(kv[br["a"]], kv[br["b"]]) if is_tr else kv[br["a"]],
                      length_km=None if is_tr else max(o["km"], 1.0), S_T=br["rate"] if is_tr else None, Pst=None,
                      nconductors=None if is_tr else 1, note="", pair_consumer=None))
        over[lid] = dict(Pmax=br["rate"], X=br["x"], nu=o["nu"], r=o["r"])
    for k, g in enumerate(gens, 1):       # приєднання блока: умовний зв'язок без відмов
        n += 1; lid = f"l{n}"
        L.append(dict(id=lid, kind="Т", a=f"g{k}", b=f"s{g['bus']}", U=kv[g["bus"]], length_km=None, S_T=g["Pmax"],
                      Pst=None, nconductors=None, note="приєднання блока", pair_consumer=None))
        over[lid] = dict(Pmax=g["Pmax"], X=1e-4, nu=0.0, r=0.0)
    for b in buses:                       # приєднання навантаження: умовний зв'язок без відмов
        if b["Pd"] > 0:
            n += 1; lid = f"l{n}"
            L.append(dict(id=lid, kind="Т", a=f"s{b['id']}", b=f"c{b['id']}", U=b["kV"], length_km=None, S_T=b["Pd"],
                          Pst=None, nconductors=None, note="приєднання навантаження", pair_consumer=None))
            over[lid] = dict(Pmax=1e6, X=1e-4, nu=0.0, r=0.0)
    cfg = gm.default_config()
    cfg.update(name="IEEE RTS-96, одна зона", vertices=V, links=L, seed_map={}, event=None, n1_hours=[])
    cfg["params"]["x0"] = {"138": 0.4, "230": 0.4}
    cfg["params"]["nu_V"] = 0.0
    return cfg, over


class RTSModel(gm.Model):
    """Те саме ядро побудови графа; параметри гілок беруться з таблиць RTS, а не з паспортних формул (4)."""

    def __init__(self, cfg, over, gens):
        super().__init__(cfg)
        for lid, o in over.items():
            d = self.L[lid]
            d["Pmax"], d["Smax"], d["X"], d["nu"], d["r"] = o["Pmax"], o["Pmax"], o["X"], o["nu"], o["r"]
        for k, g in enumerate(gens, 1):
            mttf, mttr = UNIT[g["code"]]
            self.V[f"g{k}"].update(mttf=mttf, mttr=mttr, FOR=mttr / (mttf + mttr))


# ---------------------------------------------------------------- простий граф вузлів (клас К1)
def simple_bus_graph(branches):
    edges = {}
    for k, br in enumerate(branches, 1):
        edges.setdefault(frozenset((br["a"], br["b"])), []).append(k)
    nodes = sorted({x for e in edges for x in e})

    def ncomp(skip=None):
        adj = {v: set() for v in nodes}
        for e in edges:
            if e == skip: continue
            a, b = tuple(e); adj[a].add(b); adj[b].add(a)
        seen, c = set(), 0
        for v in nodes:
            if v in seen: continue
            c += 1; st = [v]
            while st:
                x = st.pop()
                if x in seen: continue
                seen.add(x); st.extend(adj[x])
        return c
    bridges = [sorted(e) for e in edges if ncomp(e) > 1]
    return dict(nodes=len(nodes), edges=len(edges), merged=[v for v in edges.values() if len(v) > 1], bridges=bridges)


# ---------------------------------------------------------------- (а) точний розрахунок: згортка
def exact_generation(gens, load):
    caps = [int(round(g["Pmax"])) for g in gens]
    fors = [UNIT[g["code"]][1] / sum(UNIT[g["code"]]) for g in gens]
    total = sum(caps)
    p = np.zeros(total + 1); p[0] = 1.0             # p[x] = P(вимкнено x МВт)
    for c, q in zip(caps, fors):
        new = p * (1 - q)
        new[c:] += p[:-c] * q
        p = new
    avail = total - np.arange(total + 1)             # доступна потужність при вимкненні x МВт
    lolp = np.empty(len(load)); eue = np.empty(len(load))
    for k, Ld in enumerate(load):
        short = Ld - avail
        m = short > 1e-9
        lolp[k] = p[m].sum(); eue[k] = (p[m] * short[m]).sum()
    daily = lolp.reshape(-1, 24).max(axis=1)
    return dict(installed=total, LOLH_hours=float(lolp.sum()), EUE_MWh=float(eue.sum()),
                LOLE_days=float(daily.sum()), prob_mass=float(p.sum()))


# ---------------------------------------------------------------- (б) статистичне моделювання на графі
def mc_generation(M, load, years, seed=20261226, chunk=500):
    """Послідовне моделювання станів W і F вершин-джерел графа; мережа без обмежень і відмов.
    Події віднесено до початку годинного кроку, як у graphmodel.monte_carlo."""
    G = [v for v in M.vid if M.V[v]["type"] == "G"]
    cap = np.array([M.V[g]["Pmax"] for g in G]); total = cap.sum()
    Hy = len(load)
    rng = np.random.default_rng(seed)
    lol_h, eue, lol_d, lol_any = [], [], [], []
    peak_hour = load.reshape(-1, 24).argmax(axis=1)
    done = 0
    t0 = time.time()
    while done < years:
        ny = min(chunk, years - done); T = ny * Hy
        diff = np.zeros(T + 1)
        for k, g in enumerate(G):
            mttf, mttr, q = M.V[g]["mttf"], M.V[g]["mttr"], M.V[g]["FOR"]
            n = int(T / (mttf + mttr) * 1.3) + 50
            up = rng.exponential(mttf, n); dn = rng.exponential(mttr, n)
            if rng.random() < q:                     # стаціонарний початковий стан
                seq = np.empty(2 * n); seq[0::2] = dn; seq[1::2] = up; first_down = True
            else:
                seq = np.empty(2 * n); seq[0::2] = up; seq[1::2] = dn; first_down = False
            edges = np.concatenate(([0.0], np.cumsum(seq)))
            assert edges[-1] > T
            starts = edges[:-1]; ends = edges[1:]
            is_down = (np.arange(2 * n) % 2 == 0) if first_down else (np.arange(2 * n) % 2 == 1)
            a = np.floor(starts[is_down]).astype(np.int64); b = np.floor(ends[is_down]).astype(np.int64)
            keep = a < T
            a = a[keep]; b = np.minimum(b[keep], T)
            np.add.at(diff, a, cap[k]); np.add.at(diff, b, -cap[k])
        out = np.cumsum(diff[:-1])
        short = np.tile(load, ny) - (total - out)
        pos = short > 1e-9
        lol_h.extend(pos.reshape(ny, Hy).sum(axis=1).tolist())
        eue.extend(np.where(pos, short, 0.0).reshape(ny, Hy).sum(axis=1).tolist())
        lol_any.extend(pos.reshape(ny, Hy // 24, 24).any(axis=2).sum(axis=1).tolist())
        lol_d.extend(pos.reshape(ny, Hy // 24, 24)[:, np.arange(Hy // 24), peak_hour].sum(axis=1).tolist())
        done += ny
    f = lambda x: (float(np.mean(x)), float(np.std(x, ddof=1) / math.sqrt(len(x))))
    return dict(years=years, seed=seed, LOLH_hours=f(lol_h), EUE_MWh=f(eue), LOLE_days=f(lol_d), days_any_loss=f(lol_any),
                elapsed_s=round(time.time() - t0, 1))


# ---------------------------------------------------------------- перевірка шляху «транспортна задача на графі»
def lp_check(M, load, n=300, seed=7):
    """Для випадкових станів блоків у годину з дефіцитом або малим резервом порівнює недовідпуск:
    за сукупним балансом, за задачею (10) на графі без обмежень мережі та з паспортними межами гілок."""
    rng = np.random.default_rng(seed)
    G = [v for v in M.vid if M.V[v]["type"] == "G"]
    C = [v for v in M.vid if M.V[v]["type"] == "L"]
    Pn = {c: M.V[c]["Pn"] for c in C}; peak = sum(Pn.values())
    big = {lid: 1e6 for lid in M.L}
    real = {lid: M.L[lid]["Pmax"] for lid in M.L}
    hours = np.argsort(-load)[:400]
    rows = []; tries = 0
    while len(rows) < n and tries < 200000:
        tries += 1
        h = int(rng.choice(hours)); Ld = load[h]
        up = {g: (rng.random() >= M.V[g]["FOR"]) for g in G}
        avail = sum(M.V[g]["Pmax"] for g in G if up[g])
        if avail - Ld > 150: continue
        Pg = {g: (M.V[g]["Pmax"] if up[g] else 0.0) for g in G}
        Pc = {c: Pn[c] * Ld / peak for c in C}
        agg = max(0.0, Ld - avail)
        s1, _ = M.supply(Pg, Pc, big); s2, _ = M.supply(Pg, Pc, real)
        rows.append((agg, Ld - sum(s1.values()), Ld - sum(s2.values())))
    a = np.array(rows)
    return dict(states=len(rows), max_abs_diff_unlimited=float(np.abs(a[:, 0] - a[:, 1]).max()),
                mean_short_aggregate=float(a[:, 0].mean()), mean_short_with_ratings=float(a[:, 2].mean()),
                states_where_ratings_add_shortage=int((a[:, 2] - a[:, 0] > 1e-6).sum()),
                max_added_by_ratings=float((a[:, 2] - a[:, 0]).max()))


def n1_transport_peak(M):
    """Графова частина критерію N-1 у піковому зрізі (усі блоки в роботі, паспортні межі гілок)."""
    G = [v for v in M.vid if M.V[v]["type"] == "G"]; C = [v for v in M.vid if M.V[v]["type"] == "L"]
    Pg = {g: M.V[g]["Pmax"] for g in G}; Pc = {c: M.V[c]["Pn"] for c in C}
    real = {lid: M.L[lid]["Pmax"] for lid in M.L}
    base, _ = M.supply(Pg, Pc, real)
    out = dict(base_short=float(sum(Pc.values()) - sum(base.values())), violations={})
    branches = [l for l in M.L if M.V[M.L[l]["a"]]["type"] == "S" and M.V[M.L[l]["b"]]["type"] == "S"]
    for x in branches + [v for v in M.vid if M.V[v]["type"] == "S"]:
        served, _ = M.supply(Pg, Pc, real, frozenset({x}))
        sh = {c: round(Pc[c] - served[c], 1) for c in C if Pc[c] - served[c] > 1e-6}
        if sh: out["violations"][x] = sh
    out["branches_checked"] = len(branches); out["branch_violations"] = [x for x in out["violations"] if x in M.L]
    # яка гілка «замикає» потужність: стан із дефіцитом, усі блоки вузла 7 у роботі, навантаження 90 % піка
    Pc9 = {c: 0.9 * M.V[c]["Pn"] for c in C}
    Pg9 = dict(Pg); 
    for g in G:
        if M.V[g]["kind"] in ("U400", "U350"): Pg9[g] = 0.0
    s_real, _ = M.supply(Pg9, Pc9, real)
    free = dict(real); free["l11"] = 1e6
    s_free, _ = M.supply(Pg9, Pc9, free)
    agg = max(0.0, sum(Pc9.values()) - sum(Pg9.values()))
    out["bottleneck_example"] = dict(aggregate=agg, with_ratings=float(sum(Pc9.values()) - sum(s_real.values())),
                                     with_l11_unlimited=float(sum(Pc9.values()) - sum(s_free.values())))
    return out


def run(data, years=200000):
    """Повна перевірка на RTS-96; data — тека з case24_ieee_rts.m і branch.csv."""
    buses, gens, branches = read_matpower(os.path.join(data, "case24_ieee_rts.m"))
    outage = read_outage(os.path.join(data, "branch.csv"))
    peak = sum(b["Pd"] for b in buses)
    load = load_curve(peak)
    res = dict(data=dict(buses=len(buses), units=len(gens), branches=len(branches), peak_MW=peak,
                         installed_MW=sum(g["Pmax"] for g in gens), hours=len(load),
                         load_factor=float(load.mean() / peak), energy_GWh=float(load.sum() / 1000),
                         x_max_abs_diff_matpower_vs_gmlc=max(abs(a["x"] - b["x"]) for a, b in zip(branches, outage)),
                         rating_mismatch=[(a["a"], a["b"]) for a, b in zip(branches, outage) if a["rate"] != b["rate"]]))
    cfg, over = rts_config(buses, gens, branches, outage)
    M = RTSModel(cfg, over, gens)
    cnt = M.counts(); st = M.structure()
    res["graph"] = dict(n=cnt["n"], nG=cnt["nG"], nS=cnt["nS"], nL=cnt["nL"], links=cnt["L"], arcs=cnt["m"],
                        blocks=cnt["blocks"], offblock=cnt["offblock"], pairs=len(cnt["pairs"]),
                        singles=len(cnt["singles"]), check=M.check(),
                        bridges_SS=[l for l in st["bridges"] if M.V[M.L[l]["a"]]["type"] == "S" and M.V[M.L[l]["b"]]["type"] == "S"],
                        bridges_total=len(st["bridges"]), parallel_groups=st["parallel_groups"],
                        n1_reachability={k: v for k, v in st["n1_reachability"].items()},
                        cut_vertices=sorted(st["cut_vertices"]))
    res["graph"]["bridge_ends"] = [(M.L[l]["a"], M.L[l]["b"]) for l in res["graph"]["bridges_SS"]]
    res["simple_graph"] = simple_bus_graph(branches)
    res["injection"] = [dict(test=t["test"], detected=bool(t["found"])) for t in gm.injection_tests(cfg)]
    res["n1_transport_peak"] = n1_transport_peak(M)
    res["x_diff_branches"] = [(a["a"], a["b"], a["x"], b["x"]) for a, b in zip(branches, outage) if abs(a["x"] - b["x"]) > 0.002]
    res["exact"] = exact_generation(gens, load)
    res["published"] = PUBLISHED
    res["lp_check"] = lp_check(M, load)
    res["mc"] = mc_generation(M, load, years)
    return res


if __name__ == "__main__":
    data = sys.argv[1]
    years = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
    res = run(data, years)
    with open("rts_results.json", "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1, default=lambda o: o.item() if hasattr(o, "item") else list(o))
    print(json.dumps({k: res[k] for k in ("data", "exact", "published", "mc", "lp_check")}, ensure_ascii=False, indent=1,
                     default=lambda o: o.item() if hasattr(o, "item") else list(o)))
    g = res["graph"]
    print("graph:", {k: g[k] for k in ("n", "nG", "nS", "nL", "links", "arcs", "blocks", "offblock", "pairs", "singles", "check",
                                     "bridges_SS", "bridge_ends", "bridges_total", "parallel_groups", "cut_vertices")})
    print("n1 reach:", g["n1_reachability"])
    print("simple:", res["simple_graph"])
    print("injection:", res["injection"]); print("n1 peak:", res["n1_transport_peak"]); print("x diff:", res["x_diff_branches"])
