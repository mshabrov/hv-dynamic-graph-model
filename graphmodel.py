# -*- coding: utf-8 -*-
"""
graphmodel.py — обчислювальне ядро динамічної графової моделі СЕП ВН (стаття 1, пункт 4).

Та сама логіка, що в calc_p4.py, але всі вхідні дані беруться з конфігурації (dict / JSON):
  - vertices: список вершин (G/S/L) з параметрами і режимом роботи;
  - links: список фізичних зв'язків (лінії, трансформатори);
  - profiles: добові профілі (навантаження, СЕС, температура), 24 значення;
  - params: технічні й надійнісні параметри;
  - event, n1_hours, mc: сценарії перевірок.

Публічні функції:
  default_config()              — конфігурація тестового фрагмента (варіант А) зі статті
  Model(cfg)                    — побудова графа за процедурою п. 2.6
  model.check()                 — умови коректності п. 2.6 та блокова структура (12)
  injection_tests(cfg)          — інжекція навмисних помилок
  model.structure()             — мости, точки зчленування, N-1 за досяжністю
  model.run_day(event)          — 24 зрізи: DC-потокорозподіл, beta, активні дуги
  model.n1_scan(h)              — перебір одиночних відмов у зрізі h
  model.supply(...)             — транспортна задача (38) з пріоритетами
  model.monte_carlo(years, ...) — послідовне статистичне моделювання
  model.analytic_cutsets()      — аналітична оцінка за одиночними перерізами
"""
import json, math, time, zlib, copy
import numpy as np
from scipy.optimize import linprog

# ------------------------------------------------------------------ конфігурація за замовчуванням
_DEFAULT_SEED_MAP = {"l1": 788583957, "l2": 1419023084, "l3": 202386881, "l4": 239642179, "l5": 2138715493, "l6": 416818444, "l7": 1813383598, "l8": 1601637556, "l9": 398600102, "l10": 873443340, "l11": 1047500684, "l12": 1212040302, "l13": 1128702310, "l14": 963332056, "l15": 518945024, "l16": 839984454, "l17": 1978982744, "l18": 1306569878, "l19": 1661084713, "l20": 531147676, "l21": 837756717, "l22": 1172028265, "l23": 776240056, "l24": 1083591645, "l25": 655990260, "l26": 136144262, "l27": 1624976802, "l28": 126439931, "l29": 906437309, "l30": 1054531445, "g1": 79422919, "g2": 1581366877, "g3": 969333762, "g4": 1414907202, "g5": 1492491646, "g6": 1728218907, "s1": 609087660, "s2": 1746846807, "s3": 712222874, "s4": 1117791481, "s5": 1778795140, "s6": 442327933, "s7": 1609916581, "c1": 439656637, "c2": 473393217, "c3": 1060554545, "c4": 633449847, "c5": 553639378, "c6": 1198445810, "c7": 445834321, "c8": 247272080}


def default_config():
    """Тестовий фрагмент 750/330 кВ зі статті (варіант А). Варіант Б = + вершина g6 і зв'язок l30."""
    V = []
    def g(id_, U, kind, Pinst, Pmin, Pmax, mode, hours=None, x=0, y=0, note=""):
        V.append(dict(id=id_, type="G", U=U, kind=kind, Pinst=Pinst, Pmin=Pmin, Pmax=Pmax, mode=mode,
                      hours=hours or [], x=x, y=y, note=note))
    def s(id_, U, nAT=0, SAT=0, x=0, y=0, note=""):
        V.append(dict(id=id_, type="S", U=U, nAT=nAT, SAT=SAT, x=x, y=y, note=note))
    def c(id_, U, Pn, cat, mode="profile", w=None, hours=None, x=0, y=0, note=""):
        V.append(dict(id=id_, type="L", U=U, Pn=Pn, cat=cat, mode=mode, w=w, hours=hours or [], x=x, y=y, note=note))
    g("g1", [750], "АЕС", 880, 750, 750, "const", x=0, y=7, note="два блоки; 750 МВт за графіком")
    g("g2", [330], "ТЕС", 600, 100, 600, "balance", x=10.6, y=8.1, note="балансувальне джерело")
    g("g3", [330], "СЕС", 200, 0, 200, "ses", x=0, y=0)
    g("g4", [330], "ГАЕС", 250, 0, 250, "schedule", hours=[19, 20, 21], x=10.6, y=6.4, note="генераторний режим")
    g("g5", [330], "Імпорт", 400, 0, 400, "import", x=0, y=4.6, note="міждержавний перетин, пара з c8")
    s("s1", [750, 330], 2, 1000, x=2, y=7); s("s2", [750, 330], 2, 1000, x=2, y=3.6)
    s("s3", [330], x=8, y=7); s("s4", [330], x=5, y=4.3); s("s5", [330], x=2, y=0); s("s6", [330], x=8, y=0.4)
    s("s7", [330], x=11, y=0.4, note="радіальна")
    c("c1", [110], 290, "I", x=3.7, y=1.9); c("c2", [110], 230, "II", x=6.3, y=8.9); c("c3", [110], 230, "I", x=5, y=2.1)
    c("c4", [110], 145, "II", x=3.6, y=-1.6); c("c5", [110], 145, "II", x=8, y=-1.6)
    c("c6", [330], 250, "III", mode="schedule", w=0.5, hours=[0, 1, 2, 3], x=10.6, y=4.9, note="насос ГАЕС, пара з g4")
    c("c7", [110], 145, "III", x=11, y=-1.6)
    c("c8", [330], 0, "III", mode="zero", w=0.5, x=0, y=2.6, note="експорт, пара з g5")
    L = []
    def ln(id_, a, b, U, km, Pst=None, nc=None, note="", pair=None):
        L.append(dict(id=id_, kind="Л", a=a, b=b, U=U, length_km=km, S_T=None, Pst=Pst,
                      nconductors=nc or (4 if U == 750 else 1), note=note, pair_consumer=pair))
    def tr(id_, a, b, U, ST, note=""):
        L.append(dict(id=id_, kind="Т", a=a, b=b, U=U, length_km=None, S_T=ST, Pst=None, nconductors=None, note=note, pair_consumer=None))
    ln("l1", "g1", "s1", 750, 25, note="видача АЕС, коло 1"); ln("l2", "g1", "s1", 750, 25, note="видача АЕС, коло 2")
    ln("l3", "s1", "s2", 750, 250, Pst=2000, note="межа за стійкістю")
    ln("l4", "g2", "s3", 330, 10, note="видача ТЕС, коло 1"); ln("l5", "g2", "s3", 330, 10, note="видача ТЕС, коло 2")
    ln("l6", "g3", "s5", 330, 12, note="СЕС, одне коло"); ln("l7", "g4", "s3", 330, 15, note="ГАЕС", pair="c6")
    ln("l8", "s1", "s3", 330, 90); ln("l9", "s1", "s4", 330, 110, Pst=380, note="межа за стійкістю")
    ln("l10", "s2", "s4", 330, 70); ln("l11", "s2", "s5", 330, 130, Pst=380, note="межа за стійкістю")
    ln("l12", "s3", "s4", 330, 60); ln("l13", "s3", "s6", 330, 85); ln("l14", "s4", "s6", 330, 75)
    ln("l15", "s5", "s6", 330, 95); ln("l16", "s6", "s7", 330, 50, note="тупикова")
    for i, (sub, cons, ST) in enumerate([("s2", "c1", 250), ("s3", "c2", 200), ("s4", "c3", 200),
                                         ("s5", "c4", 125), ("s6", "c5", 125), ("s7", "c7", 125)]):
        tr(f"l{17 + 2 * i}", sub, cons, 330, ST, "Т1"); tr(f"l{18 + 2 * i}", sub, cons, 330, ST, "Т2")
    ln("l29", "g5", "s2", 330, 40, note="міждержавний перетин", pair="c8")
    cfg = dict(
        name="Тестовий фрагмент 750/330 кВ (варіант А)",
        vertices=V, links=L,
        profiles=dict(
            load=[0.72, 0.70, 0.68, 0.68, 0.70, 0.74, 0.80, 0.88, 0.92, 0.94, 0.95, 0.95,
                  0.94, 0.93, 0.92, 0.92, 0.94, 0.97, 1.00, 1.00, 1.00, 0.96, 0.88, 0.80],
            ses=[0, 0, 0, 0, 0, 0.02, 0.12, 0.30, 0.50, 0.70, 0.86, 0.96,
                 1.00, 0.97, 0.88, 0.74, 0.55, 0.34, 0.14, 0.03, 0, 0, 0, 0],
            temp=[19, 18, 18, 17, 17, 18, 20, 22, 24, 26, 28, 30, 32, 33, 33, 32, 31, 29, 27, 25, 23, 22, 21, 20]),
        params=dict(Idop=825, cosphi=0.9, uk=0.11, k_av=1.3, nu0_line=0.6, nu_T=0.02, nu_V=0.02,
                    r_line=10.0, r_T=768.0, r_V=12.0, x0={"750": 0.29, "330": 0.33}, Sbase=100.0,
                    wcat={"I": 3.0, "II": 2.0, "III": 1.0}, eps_rel=0.01,
                    k_theta_points=[[0, 1.24], [25, 1.0], [35, 0.88]], dt_h=1.0),
        event=dict(link="l3", start=14, end=24),
        n1_hours=[20, 13],
        mc=dict(years=300, seed=20261018),
        seed_map=dict(_DEFAULT_SEED_MAP),
    )
    return cfg


def variant_B(cfg):
    """Варіант Б: СЕС 100 МВт при радіальній підстанції s7."""
    c = copy.deepcopy(cfg)
    c["name"] = c["name"].replace("варіант А", "варіант Б")
    c["vertices"].append(dict(id="g6", type="G", U=[330], kind="СЕС", Pinst=100, Pmin=0, Pmax=100, mode="ses",
                              hours=[], x=13.2, y=0.4, note="СЕС при s7 (варіант Б)"))
    c["links"].append(dict(id="l30", kind="Л", a="g6", b="s7", U=330, length_km=8, S_T=None, Pst=None,
                           nconductors=1, note="СЕС при s7 (варіант Б)", pair_consumer=None))
    return c


# ------------------------------------------------------------------ допоміжні
def k_theta(theta, pts):
    pts = sorted(pts)
    if theta <= pts[0][0]: return pts[0][1]
    if theta >= pts[-1][0]: return pts[-1][1]
    for (t0, k0), (t1, k1) in zip(pts, pts[1:]):
        if t0 <= theta <= t1:
            return k0 + (k1 - k0) * (theta - t0) / (t1 - t0)
    return 1.0


def _seed_for(name, seed_map):
    if name in seed_map: return int(seed_map[name])
    return zlib.crc32(name.encode("utf-8")) % (2 ** 31)


class ConfigError(ValueError):
    pass


# ------------------------------------------------------------------ модель
class Model:
    def __init__(self, cfg):
        self.cfg = copy.deepcopy(cfg)
        P = self.cfg["params"]
        self.P = P
        self.V = {}
        for v in self.cfg["vertices"]:
            d = dict(v); d["U"] = set(int(u) for u in v.get("U", []))
            d["nu"], d["r"] = P["nu_V"], P["r_V"]
            if d["type"] == "L" and d.get("w") is None:
                d["w"] = P["wcat"].get(d.get("cat", "III"), 1.0)
            self.V[v["id"]] = d
        self.L = {}
        for l in self.cfg["links"]:
            d = dict(l)
            if d["a"] not in self.V or d["b"] not in self.V:
                raise ConfigError(f"зв'язок {d['id']}: невідома вершина {d['a']} або {d['b']}")
            U = int(d["U"])
            if d["kind"] == "Л":
                nc = int(d.get("nconductors") or 1)
                S = math.sqrt(3) * U * nc * P["Idop"] / 1000.0
                d["Smax"], d["Pmax"] = S, S * P["cosphi"]
                x0 = P["x0"].get(str(U)) or P["x0"].get(U)
                if x0 is None: raise ConfigError(f"немає x0 для {U} кВ")
                d["X"] = x0 * float(d["length_km"]) / (U ** 2 / P["Sbase"])
                d["nu"] = P["nu0_line"] * float(d["length_km"]) / 100.0
                d["r"] = P["r_line"]
            else:
                ST = float(d["S_T"])
                d["Smax"], d["Pmax"] = ST, ST * P["cosphi"]
                d["X"] = P["uk"] * P["Sbase"] / ST
                d["nu"] = P["nu_T"]; d["r"] = P["r_T"]
            self.L[l["id"]] = d
        order = {"G": 0, "S": 1, "L": 2}
        def key(v):
            num = "".join(ch for ch in v if ch.isdigit())
            return (order[self.V[v]["type"]], int(num) if num else 0, v)
        self.vid = sorted(self.V, key=key)
        self.idx = {v: i for i, v in enumerate(self.vid)}
        self.build_arcs()

    # ---- крок 4 процедури п. 2.6
    def _sources_beyond(self, lid):
        d = self.L[lid]
        adj = {}
        for k, e in self.L.items():
            if k == lid: continue
            adj.setdefault(e["a"], set()).add(e["b"]); adj.setdefault(e["b"], set()).add(e["a"])
        seen, stack = set(), [d["b"]]
        while stack:
            x = stack.pop()
            if x in seen: continue
            seen.add(x); stack.extend(adj.get(x, ()))
        return any(self.V[x]["type"] == "G" for x in seen)

    def build_arcs(self):
        self.E = []
        n = 0
        self.arc_rule = {}
        for lid, d in self.L.items():
            ta, tb = self.V[d["a"]]["type"], self.V[d["b"]]["type"]
            if ta == "G" and tb == "S":
                n += 1; self.E.append((f"e{n}", d["a"], d["b"], lid, +1)); rule = "джерело → підстанція"
                if d.get("pair_consumer"):
                    pc = d["pair_consumer"]
                    if pc not in self.V or self.V[pc]["type"] != "L":
                        raise ConfigError(f"зв'язок {lid}: pair_consumer {pc} не є споживачем")
                    n += 1; self.E.append((f"e{n}", d["b"], pc, lid, -1)); rule = "пара «джерело → підстанція», «підстанція → споживач»"
            elif ta == "S" and tb == "L":
                n += 1; self.E.append((f"e{n}", d["a"], d["b"], lid, +1)); rule = "підстанція → споживач"
            elif ta == "S" and tb == "S":
                n += 1; self.E.append((f"e{n}", d["a"], d["b"], lid, +1))
                if self._sources_beyond(lid):
                    n += 1; self.E.append((f"e{n}", d["b"], d["a"], lid, -1)); rule = "пара зустрічних дуг (за лінією є джерело)"
                else:
                    rule = "одна дуга (тупикова: за лінією немає джерел)"
            else:
                raise ConfigError(f"недопустимий зв'язок {lid}: {ta}→{tb} (дозволено G→S, S→S, S→L)")
            self.arc_rule[lid] = rule

    # ---- матриці
    def adjacency(self, arcs=None):
        arcs = self.E if arcs is None else arcs
        A = np.zeros((len(self.vid), len(self.vid)), dtype=int)
        for (_, i, j, _, _) in arcs: A[self.idx[i], self.idx[j]] += 1
        return A

    def counts(self):
        nG = sum(d["type"] == "G" for d in self.V.values()); nS = sum(d["type"] == "S" for d in self.V.values())
        nL = sum(d["type"] == "L" for d in self.V.values())
        A = self.adjacency()
        blocks = dict(GS=int(A[:nG, nG:nG + nS].sum()), SS=int(A[nG:nG + nS, nG:nG + nS].sum()), SL=int(A[nG:nG + nS, nG + nS:].sum()))
        cnt = {}
        for (_, _, _, lid, _) in self.E: cnt[lid] = cnt.get(lid, 0) + 1
        return dict(n=len(self.V), nG=nG, nS=nS, nL=nL, L=len(self.L), m=len(self.E), blocks=blocks,
                    offblock=int(A.sum() - sum(blocks.values())),
                    pairs=[l for l, c in cnt.items() if c == 2], singles=[l for l, c in cnt.items() if c == 1])

    # ---- умови коректності
    def check(self):
        viol = []
        outdeg = {v: 0 for v in self.V}; indeg = {v: 0 for v in self.V}
        for (_, i, j, _, _) in self.E: outdeg[i] += 1; indeg[j] += 1
        for v, d in self.V.items():
            if d["type"] == "G" and (indeg[v] > 0 or outdeg[v] == 0):
                viol.append(f"У1 (степені): джерело {v}: вхідних {indeg[v]}, вихідних {outdeg[v]}")
            if d["type"] == "L" and (outdeg[v] > 0 or indeg[v] == 0):
                viol.append(f"У1 (степені): споживач {v}: вхідних {indeg[v]}, вихідних {outdeg[v]}")
        for lid, d in self.L.items():
            if d["kind"] == "Л" and (int(d["U"]) not in self.V[d["a"]]["U"] or int(d["U"]) not in self.V[d["b"]]["U"]):
                viol.append(f"У2 (напруги): лінія {lid} {d['U']} кВ не узгоджена з класами напруги {d['a']}/{d['b']}")
        reach = self.reach(self.E, set())
        for v, d in self.V.items():
            if d["type"] == "L" and v not in reach:
                viol.append(f"У3 (досяжність): споживач {v} недосяжний з жодного джерела")
        cnt = {}
        for (_, _, _, lid, _) in self.E: cnt[lid] = cnt.get(lid, 0) + 1
        for lid, c in cnt.items():
            if c > 2: viol.append(f"У4 (зустрічні дуги): зв'язок {lid} має {c} дуг")
        for (_, i, j, lid, _) in self.E:
            if (self.V[i]["type"], self.V[j]["type"]) not in {("G", "S"), ("S", "S"), ("S", "L")}:
                viol.append(f"(12) блокова структура: дуга {i}→{j} ({lid}) поза допустимими блоками")
        return viol

    def reach(self, arcs, failed):
        succ = {}
        for (_, i, j, _, _) in arcs: succ.setdefault(i, set()).add(j)
        seen, stack = set(), [v for v, d in self.V.items() if d["type"] == "G" and v not in failed]
        while stack:
            x = stack.pop()
            if x in seen: continue
            seen.add(x); stack.extend(succ.get(x, ()))
        return seen

    # ---- фізичний мультиграф
    def phys_edges(self):
        out = [(lid, d["a"], d["b"]) for lid, d in self.L.items()]
        out += [(lid, d["b"], d["pair_consumer"]) for lid, d in self.L.items() if d.get("pair_consumer")]
        return out

    def components(self, exclude_edge=None, exclude_vertex=None):
        adj = {v: set() for v in self.V if v != exclude_vertex}
        for (lid, a, b) in self.phys_edges():
            if lid == exclude_edge or exclude_vertex in (a, b): continue
            adj[a].add(b); adj[b].add(a)
        seen, comps = set(), []
        for v in adj:
            if v in seen: continue
            comp, stack = set(), [v]
            while stack:
                x = stack.pop()
                if x in comp: continue
                comp.add(x); stack.extend(adj[x])
            seen |= comp; comps.append(comp)
        return comps

    def structure(self):
        base = len(self.components())
        bridges = [lid for lid in self.L if len(self.components(exclude_edge=lid)) > base]
        cut = {}
        for v in self.V:
            if self.V[v]["type"] != "S": continue
            comps = self.components(exclude_vertex=v)
            if len(comps) > base:
                cut[v] = [sorted(c) for c in comps if not any(self.V[x]["type"] == "G" for x in c)]
        n1 = {}
        for x in list(self.L) + [v for v in self.V if self.V[v]["type"] == "S"]:
            r = self.reach(self.slice_arcs({x}), {x})
            lost = [c for c, d in self.V.items() if d["type"] == "L" and c not in r]
            if lost: n1[x] = lost
        # паралельні фізичні зв'язки
        par = {}
        for lid, d in self.L.items():
            par.setdefault(frozenset((d["a"], d["b"])), []).append(lid)
        parallel = [v for v in par.values() if len(v) > 1]
        return dict(bridges=bridges, cut_vertices=cut, n1_reachability=n1, parallel_groups=parallel)

    # ---- доступність і зріз
    def slice_arcs(self, failed, flows=None):
        arcs = []
        for arc in self.E:
            eid, i, j, lid, sgn = arc
            if lid in failed or i in failed or j in failed: continue
            if flows is not None and lid in flows:
                f = flows[lid]
                if abs(f) > self.P["eps_rel"] * self.L[lid]["Pmax"] and sgn * f <= 0: continue
            arcs.append(arc)
        return arcs

    # ---- режим години h
    def pmax_t(self, h, post_fault=False):
        kt = k_theta(self.cfg["profiles"]["temp"][h], self.P["k_theta_points"])
        out = {}
        for lid, d in self.L.items():
            if d["kind"] == "Л":
                pt = d["Pmax"] * kt
                out[lid] = min(pt, d["Pst"]) if d.get("Pst") else pt
            else:
                out[lid] = d["Pmax"] * (self.P["k_av"] if post_fault else 1.0)
        return out

    def dispatch(self, h):
        """Навантаження, доступні потужності джерел і базова видача (балансує джерело з mode=balance)."""
        pr = self.cfg["profiles"]
        Pc, Pg_av, Pg = {}, {}, {}
        for v, d in self.V.items():
            if d["type"] == "L":
                m = d.get("mode", "profile")
                if m == "profile": Pc[v] = float(d["Pn"]) * pr["load"][h]
                elif m == "schedule": Pc[v] = float(d["Pn"]) if h in set(d.get("hours", [])) else 0.0
                elif m == "const": Pc[v] = float(d["Pn"])
                else: Pc[v] = 0.0
            elif d["type"] == "G":
                m = d.get("mode", "const")
                if m == "ses": Pg_av[v] = float(d["Pinst"]) * pr["ses"][h]
                elif m == "schedule": Pg_av[v] = float(d["Pmax"]) if h in set(d.get("hours", [])) else 0.0
                else: Pg_av[v] = float(d["Pmax"])
        for v, p in Pg_av.items():
            m = self.V[v].get("mode", "const")
            Pg[v] = 0.0 if m in ("balance", "import") else p
        bal = [v for v, d in self.V.items() if d["type"] == "G" and d.get("mode") == "balance"]
        need = sum(Pc.values()) - sum(Pg.values())
        if bal:
            Pg[bal[0]] = need
        return Pg, Pc, Pg_av

    def dc_flow(self, P_inj, failed=frozenset()):
        active = [v for v in self.V if v not in failed]
        links = {lid: d for lid, d in self.L.items() if lid not in failed and d["a"] in active and d["b"] in active}
        pe = [(lid, d["a"], d["b"]) for lid, d in links.items()]
        pe += [(lid, d["b"], d["pair_consumer"]) for lid, d in links.items() if d.get("pair_consumer") and d["pair_consumer"] in active]
        adj = {v: set() for v in active}
        for (lid, a, b) in pe: adj[a].add(b); adj[b].add(a)
        flows, comps, seen = {}, [], set()
        for v in active:
            if v in seen: continue
            comp, stack = [], [v]
            while stack:
                x = stack.pop()
                if x in seen: continue
                seen.add(x); comp.append(x); stack.extend(adj[x])
            comps.append(comp)
        Sb = self.P["Sbase"]
        for comp in comps:
            if len(comp) == 1: continue
            ix = {v: k for k, v in enumerate(comp)}; m = len(comp)
            B = np.zeros((m, m))
            edges = [(lid, a, b) for (lid, a, b) in pe if a in ix and b in ix]
            for (lid, a, b) in edges:
                y = 1.0 / links[lid]["X"]
                B[ix[a], ix[a]] += y; B[ix[b], ix[b]] += y; B[ix[a], ix[b]] -= y; B[ix[b], ix[a]] -= y
            p = np.array([P_inj.get(v, 0.0) for v in comp]) / Sb
            theta = np.zeros(m)
            theta[1:] = np.linalg.solve(B[1:, 1:], p[1:])
            for (lid, a, b) in edges:
                flows[lid] = flows.get(lid, 0.0) + (theta[ix[a]] - theta[ix[b]]) / links[lid]["X"] * Sb
        return flows, comps

    def run_day(self, event=None):
        """24 зрізи. event = dict(link, start, end) або None."""
        rows = []
        for h in range(24):
            failed = set()
            if event and event.get("link") and event["start"] <= h < event["end"]:
                failed.add(event["link"])
            Pg, Pc, Pg_av = self.dispatch(h)
            inj = {}
            for g_, p in Pg.items(): inj[g_] = inj.get(g_, 0) + p
            for c_, p in Pc.items(): inj[c_] = inj.get(c_, 0) - p
            flows, _ = self.dc_flow(inj, frozenset(failed))
            Pm = self.pmax_t(h, post_fault=bool(failed))
            beta = {lid: abs(f) / Pm[lid] for lid, f in flows.items()}
            arcs = self.slice_arcs(failed, flows)
            rows.append(dict(h=h, failed=sorted(failed), temp=self.cfg["profiles"]["temp"][h],
                             kt=k_theta(self.cfg["profiles"]["temp"][h], self.P["k_theta_points"]),
                             Pg=Pg, Pc=Pc, flows=flows, beta=beta, nE=len(arcs),
                             active_arcs=[a[0] for a in arcs]))
        return rows

    # ---- перебір N-1
    def n1_scan(self, h):
        Pg, Pc, Pg_av = self.dispatch(h)
        res = []
        elements = list(self.L) + [v for v in self.V if self.V[v]["type"] in ("S", "G")]
        bal = [v for v, d in self.V.items() if d["type"] == "G" and d.get("mode") == "balance"]
        imps = [v for v, d in self.V.items() if d["type"] == "G" and d.get("mode") == "import"]
        consts = [v for v, d in self.V.items() if d["type"] == "G" and d.get("mode") == "const"]
        for x in elements:
            failed = {x}
            active = [v for v in self.V if v not in failed]
            adj = {v: set() for v in active}
            for lid, d in self.L.items():
                if lid in failed or d["a"] in failed or d["b"] in failed: continue
                adj[d["a"]].add(d["b"]); adj[d["b"]].add(d["a"])
                pc = d.get("pair_consumer")
                if pc and pc in adj: adj[d["b"]].add(pc); adj[pc].add(d["b"])
            seen, comps = set(), []
            for v in active:
                if v in seen: continue
                comp, stack = set(), [v]
                while stack:
                    y = stack.pop()
                    if y in comp: continue
                    comp.add(y); stack.extend(adj[y])
                seen |= comp; comps.append(comp)
            injx, lost, deficit, notes = {}, [], 0.0, []
            for comp in comps:
                gens = [v for v in comp if self.V[v]["type"] == "G"]
                loads = [v for v in comp if self.V[v]["type"] == "L"]
                if not gens:
                    for v in loads:
                        if Pc[v] > 0: lost.append(v)
                    for v in comp: injx[v] = 0.0
                    continue
                for v in comp:
                    if self.V[v]["type"] == "G":
                        injx[v] = Pg_av[v] if self.V[v].get("mode") in ("ses", "schedule") else 0.0
                    elif self.V[v]["type"] == "L":
                        injx[v] = -Pc[v]
                need = -sum(injx.get(v, 0) for v in comp)
                for g_ in consts:  # керовані базові джерела (АЕС): 0..Pmax
                    if g_ in comp:
                        a = min(max(need, 0.0), float(self.V[g_]["Pmax"])); injx[g_] = a; need -= a
                for g_ in bal:
                    if g_ in comp:
                        tmin, tmax = float(self.V[g_]["Pmin"]), float(self.V[g_]["Pmax"])
                        tt = min(max(need, tmin), tmax)
                        if need < tmin:
                            for gc in consts:
                                if gc in comp and injx[gc] >= (tmin - need):
                                    injx[gc] -= (tmin - need); notes.append(f"{gc} розвантажено"); break
                        injx[g_] = tt; need -= tt
                for g_ in imps:
                    if need > 1e-6 and g_ in comp:
                        imp = min(need, float(self.V[g_]["Pmax"])); injx[g_] = imp; need -= imp
                        notes.append(f"імпорт {g_} {imp:.0f} МВт")
                if need > 1e-6:
                    deficit += need; rest = need
                    for v in sorted(loads, key=lambda c: self.V[c]["w"]):
                        cut = min(rest, Pc[v]); injx[v] += cut; rest -= cut
                        if cut > 1e-6: lost.append(f"{v}:{cut:.0f}")
                        if rest <= 1e-6: break
                elif need < -1e-6:
                    for v in gens:
                        if injx.get(v, 0) > 0:
                            cut = min(injx[v], -need); injx[v] -= cut; need += cut
                            if need >= -1e-6: break
                    if -need > 1e-6: notes.append("незбалансований острів")
            flows, _ = self.dc_flow(injx, frozenset(failed))
            Pm = self.pmax_t(h, post_fault=True)
            over = {lid: round(abs(f) / Pm[lid], 2) for lid, f in flows.items() if abs(f) / Pm[lid] > 1.0}
            mb = max(((lid, abs(f) / Pm[lid]) for lid, f in flows.items()), key=lambda kv: kv[1]) if flows else ("-", 0.0)
            # графова частина (38): транспортна задача
            served, _ = self.supply(Pg_av, Pc, Pm, frozenset(failed))
            short = {c_: round(Pc[c_] - served[c_], 1) for c_ in Pc if Pc[c_] - served[c_] > 1e-6}
            verdict = []
            if short: verdict.append("графова частина")
            if over: verdict.append("режимна частина")
            res.append(dict(element=x, lost_reach=[v for v in lost if ":" not in v], deficit=round(deficit, 1),
                            shed=[v for v in lost if ":" in v], short_38=short, total_short=round(sum(short.values()), 1),
                            overloads=over, max_beta=round(float(mb[1]), 2), max_beta_link=mb[0],
                            notes="; ".join(notes), verdict=("порушено: " + ", ".join(verdict)) if verdict else "виконано"))
        return res

    # ---- транспортна задача (38)
    def supply(self, Pg, Pc, Pmax_t, failed=frozenset()):
        arcs = self.slice_arcs(failed)
        aid = {a[0]: k for k, a in enumerate(arcs)}
        G = [v for v in self.vid if self.V[v]["type"] == "G" and v not in failed]
        C = [v for v in self.vid if self.V[v]["type"] == "L" and v not in failed]
        nE, nG, nC = len(arcs), len(G), len(C)
        nvar = nE + nG + nC
        c = np.zeros(nvar)
        for k, cc in enumerate(C): c[nE + nG + k] = -self.V[cc]["w"]
        Aeq, beq = [], []
        for v in self.vid:
            if v in failed: continue
            row = np.zeros(nvar)
            for (eid, i, j, lid, _) in arcs:
                if i == v: row[aid[eid]] += 1
                if j == v: row[aid[eid]] -= 1
            if v in G: row[nE + G.index(v)] -= 1
            if v in C: row[nE + nG + C.index(v)] += 1
            if np.any(row != 0): Aeq.append(row); beq.append(0.0)
        Aub, bub = [], []
        for lid in self.L:
            if lid in failed: continue
            row = np.zeros(nvar); any_ = False
            for (eid, i, j, l2, _) in arcs:
                if l2 == lid: row[aid[eid]] = 1; any_ = True
            if any_: Aub.append(row); bub.append(Pmax_t[lid])
        bounds = [(0, None)] * nE + [(0, max(0.0, Pg.get(g_, 0.0))) for g_ in G] + [(0, max(0.0, Pc.get(cc, 0.0))) for cc in C]
        res = linprog(c, A_ub=np.array(Aub) if Aub else None, b_ub=bub if bub else None,
                      A_eq=np.array(Aeq) if Aeq else None, b_eq=beq if beq else None, bounds=bounds, method="highs")
        if res.status != 0: raise RuntimeError(res.message)
        served = {cc: float(res.x[nE + nG + k]) for k, cc in enumerate(C)}
        for cc in self.vid:
            if self.V[cc]["type"] == "L" and cc in failed: served[cc] = 0.0
        return served, {arcs[k][0]: float(res.x[k]) for k in range(nE)}

    # ---- Монте-Карло
    def monte_carlo(self, years, seed=20261018, progress=None):
        elems = list(self.L) + list(self.V)
        smap = self.cfg.get("seed_map", {})
        rngs = {x: np.random.default_rng([int(seed), _seed_for(x, smap)]) for x in elems}
        nu = np.array([self.L[x]["nu"] if x in self.L else self.V[x]["nu"] for x in elems])
        rr = np.array([self.L[x]["r"] if x in self.L else self.V[x]["r"] for x in elems])
        cons = [v for v in self.vid if self.V[v]["type"] == "L"]
        H = 8760
        hours_short = {c_: 0.0 for c_ in cons}; ens = {c_: 0.0 for c_ in cons}
        yearly = {c_: [] for c_ in cons}; yearly_w = []
        events = 0; hours_any = 0; cache = {}; state_stats = {}
        t0 = time.time()
        for y in range(years):
            down = np.zeros((H, len(elems)), dtype=bool)
            for k in range(len(elems)):
                if nu[k] <= 0: continue
                t = 0.0; rng = rngs[elems[k]]
                while True:
                    t += rng.exponential(H / nu[k])
                    if t >= H: break
                    d = rng.exponential(rr[k])
                    a, b = int(math.floor(t)), int(math.floor(t + d))  # події відносять до початку кроку
                    down[a:min(b, H), k] = True
                    events += 1; t += d
            anyh = np.nonzero(down.any(axis=1))[0]
            hours_any += len(anyh)
            hs = {c_: 0.0 for c_ in cons}; wens = 0.0
            for h in anyh:
                hod = int(h % 24)
                failed = frozenset(elems[k] for k in np.nonzero(down[h])[0])
                key = (failed, hod)
                if key not in cache:
                    Pg, Pc, Pg_av = self.dispatch(hod)
                    Pm = self.pmax_t(hod, post_fault=True)
                    served, _ = self.supply(Pg_av, Pc, Pm, failed)
                    cache[key] = {c_: max(0.0, Pc[c_] - served[c_]) for c_ in cons}
                sh = cache[key]
                for c_ in cons:
                    if sh[c_] > 1e-6:
                        hours_short[c_] += 1; ens[c_] += sh[c_]; hs[c_] += 1; wens += self.V[c_]["w"] * sh[c_]
                        kk = (c_, "+".join(sorted(failed)))
                        state_stats[kk] = state_stats.get(kk, 0) + 1
            for c_ in cons: yearly[c_].append(hs[c_])
            yearly_w.append(wens)
            if progress and (y % max(1, years // 100) == 0 or y == years - 1):
                progress((y + 1) / years)
        yrs = max(years, 1)
        res = dict(years=years, seed=seed, events=events, events_per_year=events / yrs, hours_any=hours_any,
                   frac_hours_any=hours_any / (yrs * H), cache_size=len(cache), elapsed_s=round(time.time() - t0, 1),
                   sum_nu=float(nu.sum()),
                   per_consumer={c_: dict(T=hours_short[c_] / yrs,
                                          T_se=float(np.std(yearly[c_], ddof=1) / math.sqrt(yrs)) if yrs > 1 else 0.0,
                                          W=ens[c_] / yrs) for c_ in cons},
                   W_sum=float(np.mean(yearly_w)), W_sum_se=float(np.std(yearly_w, ddof=1) / math.sqrt(yrs)) if yrs > 1 else 0.0,
                   yearly=yearly,
                   state_stats=sorted(((c_, st, cnt / yrs) for (c_, st), cnt in state_stats.items()), key=lambda r: -r[2]))
        return res

    # ---- аналітика
    def U_of(self, x):
        d = self.L[x] if x in self.L else self.V[x]
        return d["nu"] * d["r"] / (8760 + d["nu"] * d["r"])

    def analytic_cutsets(self):
        """Структурна аналітична оцінка (клас К5): елементи, одиночна відмова яких робить споживача недосяжним
        з жодного джерела, вважають послідовними: U_c = (1 - prod(1 - U_x)) * phi_c, де phi_c — частка годин доби,
        у які споживач має навантаження. Паралельні групи (U^2) і дефіцит генерації не враховано."""
        cons = [v for v in self.vid if self.V[v]["type"] == "L"]
        duty = {}
        for c_ in cons:
            duty[c_] = sum(1 for h in range(24) if self.dispatch(h)[1][c_] > 1e-6) / 24.0
        out = {}
        elems = list(self.L) + [v for v in self.V]
        for c_ in cons:
            cut = []
            for x in elems:
                if x == c_: cut.append(x); continue
                r = self.reach(self.slice_arcs({x}), {x})
                if c_ not in r: cut.append(x)
            U = 1.0
            for x in cut: U *= (1 - self.U_of(x))
            Uc = (1 - U) * duty[c_]
            out[c_] = dict(cutset=cut, duty=duty[c_], U=Uc, hours=Uc * 8760)
        return out


# ------------------------------------------------------------------ інжекція помилок
def injection_tests(cfg):
    """Чотири навмисні помилки вихідних даних; повертає, що саме виявила перевірка."""
    out = []
    # а) дуга зі споживача
    try:
        M = Model(cfg)
        c_ = next(v for v in M.vid if M.V[v]["type"] == "L" and M.V[v].get("Pn", 0) > 0)
        s_ = next(l["a"] for l in cfg["links"] if l["b"] == c_)
        lid = next(l["id"] for l in cfg["links"] if l["b"] == c_)
        M.E.append(("eX", c_, s_, lid, -1))
        out.append(dict(test=f"дуга зі споживача {c_} до {s_}", found=M.check()))
    except StopIteration:
        pass
    # б) напруга лінії не збігається
    c2 = copy.deepcopy(cfg)
    ln_ = next((l for l in c2["links"] if l["kind"] == "Л"), None)
    if ln_:
        ln_["U"] = 999
        try: out.append(dict(test=f"лінія {ln_['id']}: напруга 999 кВ", found=Model(c2).check()))
        except ConfigError as e: out.append(dict(test=f"лінія {ln_['id']}: напруга 999 кВ", found=[str(e)]))
    # в) вилучення зв'язку, що робить споживача недосяжним (перший міст до споживача)
    M = Model(cfg); st = M.structure()
    cand = [l for l, lost in st["n1_reachability"].items() if l in M.L]
    if cand:
        c3 = copy.deepcopy(cfg); c3["links"] = [l for l in c3["links"] if l["id"] != cand[0]]
        try: out.append(dict(test=f"вилучено зв'язок {cand[0]}", found=Model(c3).check()))
        except ConfigError as e: out.append(dict(test=f"вилучено зв'язок {cand[0]}", found=[str(e)]))
    # г) дуга джерело → споживач
    M = Model(cfg)
    g_ = next(v for v in M.vid if M.V[v]["type"] == "G"); c_ = next(v for v in M.vid if M.V[v]["type"] == "L")
    M.E.append(("eY", g_, c_, list(M.L)[0], +1))
    out.append(dict(test=f"пряма дуга {g_} → {c_}", found=M.check()))
    return out


def load_config(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def save_config(cfg, path):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(cfg, f, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    import sys
    cfg = default_config()
    M = Model(cfg)
    print(M.counts()); print("перевірка:", M.check() or "усі умови виконано")
    print(M.structure()["bridges"])
    day = M.run_day(cfg["event"]); print("beta l9 20:00 =", round(day[20]["beta"]["l9"], 3))
    n1 = M.n1_scan(20); print([r["element"] for r in n1 if r["verdict"] != "виконано"])
    yrs = int(sys.argv[1]) if len(sys.argv) > 1 else 50
    mc = M.monte_carlo(yrs); print({k: round(v["T"], 3) for k, v in mc["per_consumer"].items()}, mc["elapsed_s"], "с")
    print({k: round(v["hours"], 3) for k, v in M.analytic_cutsets().items()})
