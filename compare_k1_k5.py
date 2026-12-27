# -*- coding: utf-8 -*-
"""
compare_k1_k5.py — порівняння трьох підходів на тестовому фрагменті 750/330 кВ (стаття 1).

  К1  — чисто топологічна модель: простий неорієнтований граф (паралельні кола злито),
        аналіз мостів і зв'язності.
  К5  — статичний двостановий метод мінімальних перерізів (Billinton–Allan), критерій
        відмови — втрата неперервності живлення; перерізи 1-го і 2-го порядку;
        W = T * P_сер.
  М   — запропонована модель: зрізи G(t), транспортна задача з пріоритетами, режимна
        перевірка. Показники отримано двома незалежними способами:
          (а) точним перебором станів (усі одиночні й подвійні відмови x 24 години доби);
          (б) послідовним статистичним моделюванням (5000 років, graphmodel.monte_carlo).

Запуск:  python3 compare_k1_k5.py [A|B|all] [--mc РОКІВ]
Результат: compare_results.json (+ друк таблиць).
"""
import sys, json, time, itertools, math
import graphmodel as gm

H = 8760.0


# ---------------------------------------------------------------- спільне
def elements(M):
    return list(M.L) + list(M.V)


def U_map(M):
    return {x: M.U_of(x) for x in elements(M)}


def consumers(M):
    return [v for v in M.vid if M.V[v]["type"] == "L"]


def avg_load(M):
    out = {c: 0.0 for c in consumers(M)}
    for h in range(24):
        Pc = M.dispatch(h)[1]
        for c in out: out[c] += Pc[c] / 24.0
    return out


# ---------------------------------------------------------------- К1: простий граф
def k1_analysis(M):
    """Простий неорієнтований граф на тих самих вершинах; паралельні зв'язки зливаються в одне ребро."""
    simple = {}
    for (lid, a, b) in M.phys_edges():
        simple.setdefault(frozenset((a, b)), []).append(lid)
    nodes = list(M.V)

    def comps(skip_edge=None, skip_node=None):
        adj = {v: set() for v in nodes if v != skip_node}
        for e in simple:
            if e == skip_edge: continue
            a, b = tuple(e)
            if skip_node in (a, b): continue
            adj[a].add(b); adj[b].add(a)
        seen, out = set(), []
        for v in adj:
            if v in seen: continue
            comp, st = set(), [v]
            while st:
                x = st.pop()
                if x in comp: continue
                comp.add(x); st.extend(adj[x])
            seen |= comp; out.append(comp)
        return out

    base = len(comps())
    bridges = [e for e in simple if len(comps(skip_edge=e)) > base]
    artic = [v for v in nodes if len(comps(skip_node=v)) > base]
    # вердикт К1 для кожного фізичного зв'язку: «критичний», якщо його ребро простого графа — міст
    link_flag = {}
    for e, lids in simple.items():
        for lid in lids:
            link_flag.setdefault(lid, False)
            if e in bridges: link_flag[lid] = True
    return dict(n=len(nodes), edges_simple=len(simple), links_physical=len(M.L),
                merged_groups=[sorted(set(v)) for v in simple.values() if len(set(v)) > 1],
                bridges=[sorted(set(simple[e])) for e in bridges],
                articulation=artic, link_flag=link_flag)


# ---------------------------------------------------------------- К5: мінімальні перерізи
def k5_cutsets(M, sources=None):
    """Мінімальні перерізи 1-го і 2-го порядку за критерієм неперервності (фізичний мультиграф,
    відмовляти можуть і зв'язки, і вершини). sources — які джерела вважати джерелами живлення."""
    els = elements(M)
    U = U_map(M)
    src = [v for v in M.V if M.V[v]["type"] == "G"] if sources is None else list(sources)
    pe = M.phys_edges()
    cons = consumers(M)

    def connected(failed):
        adj = {v: set() for v in M.V if v not in failed}
        for (lid, a, b) in pe:
            if lid in failed or a in failed or b in failed: continue
            adj[a].add(b); adj[b].add(a)
        seen, st = set(), [s for s in src if s not in failed]
        while st:
            x = st.pop()
            if x in seen: continue
            seen.add(x); st.extend(adj[x])
        return seen

    reach1 = {x: connected({x}) for x in els}
    out = {}
    Lavg = avg_load(M)
    for c in cons:
        c1 = [x for x in els if c not in reach1[x]]
        rest = [x for x in els if x not in c1]
        c2 = [(x, y) for x, y in itertools.combinations(rest, 2) if c not in connected({x, y})]
        u1 = sum(U[x] for x in c1)
        u2 = sum(U[x] * U[y] for x, y in c2)
        T = (u1 + u2) * H
        out[c] = dict(cut1=c1, cut2=["+".join(p) for p in c2], T1=u1 * H, T2=u2 * H, T=T,
                      Lavg=Lavg[c], W=T * Lavg[c])
    return out


# ---------------------------------------------------------------- М: точний перебір станів
def state_table(M, order=2, log=None):
    """Таблиця недовідпуску за станами: для кожного набору F з не більш ніж `order` одночасно
    відмовлених елементів — кількість годин доби з недовідпуском і сумарний недовідпуск за добу
    для кожного споживача (24 зрізи, транспортна задача (38)). Від nu і r таблиця не залежить."""
    els = elements(M)
    cons = consumers(M)
    hourly = [(M.dispatch(h), M.pmax_t(h, post_fault=True), M.pmax_t(h, post_fault=False)) for h in range(24)]
    nlp = 0
    base_short = 0.0
    for h in range(24):
        (Pg, Pc, Pg_av), _, Pm0 = hourly[h]
        served, _ = M.supply(Pg_av, Pc, Pm0, frozenset()); nlp += 1
        base_short += sum(max(0.0, Pc[c] - served[c]) for c in cons)
    t0 = time.time()
    states = []
    for k in range(1, order + 1):
        for F in itertools.combinations(els, k):
            fs = frozenset(F)
            hrs = {}; sh = {}
            for h in range(24):
                (Pg, Pc, Pg_av), Pm, _ = hourly[h]
                served, _ = M.supply(Pg_av, Pc, Pm, fs); nlp += 1
                for c in cons:
                    s = Pc[c] - served[c]
                    if s > 1e-6:
                        hrs[c] = hrs.get(c, 0) + 1; sh[c] = sh.get(c, 0.0) + s
            states.append((list(F), hrs, sh))
        if log: log(f"  порядок {k}: {time.time() - t0:.0f} с")
    return dict(elements=els, consumers=cons, order=order, states=states, lp_calls=nlp,
                base_short=base_short, elapsed_s=round(time.time() - t0, 1),
                w={c: M.V[c]["w"] for c in cons})


def indices_from_table(tab, U):
    """Показники T_c, W_c за таблицею станів і коефіцієнтами неготовності U (dict елемент -> U)."""
    els, cons = tab["elements"], tab["consumers"]
    p0 = 1.0
    for x in els: p0 *= (1.0 - U[x])
    T = {c: 0.0 for c in cons}; W = {c: 0.0 for c in cons}
    T_ord = {k: {c: 0.0 for c in cons} for k in range(1, tab["order"] + 1)}
    contrib = {}
    mass = p0
    for F, hrs, sh in tab["states"]:
        p = p0
        for x in F: p *= U[x] / (1.0 - U[x])
        mass += p
        for c, n in hrs.items():
            dT = H * p * n / 24.0
            T[c] += dT; W[c] += H * p * sh[c] / 24.0
            T_ord[len(F)][c] += dT
            contrib[(c, "+".join(F))] = dT
    top = sorted(((c, st, v) for (c, st), v in contrib.items()), key=lambda r: -r[2])
    return dict(T=T, W=W, T_order1=T_ord[1], T_order2=T_ord.get(2, {}),
                prob_mass=mass, residual=1.0 - mass, residual_hours=(1.0 - mass) * H,
                top_states=top[:40], W_weighted=sum(tab["w"][c] * W[c] for c in cons))


def model_enumeration(M, order=2, log=None):
    """Математичне сподівання T_c і W_c за моделлю: сума за станами з не більш ніж `order`
    одночасно відмовлених елементів."""
    tab = state_table(M, order, log)
    res = indices_from_table(tab, U_map(M))
    res.update(lp_calls=tab["lp_calls"], base_short=tab["base_short"], elapsed_s=tab["elapsed_s"])
    return res


# ---------------------------------------------------------------- режимна частина і реверс
def regime_summary(M, hours=(20, 13)):
    out = {}
    for h in hours:
        res = M.n1_scan(h)
        out[str(h)] = dict(
            total=len(res),
            graph_part={r["element"]: {k: float(v) for k, v in r["short_38"].items()} for r in res if r["short_38"]},
            regime_part={r["element"]: {k: float(v) for k, v in r["overloads"].items()} for r in res if r["overloads"]})
    day = M.run_day(None)
    rev = {}
    for lid in M.L:
        signs = [1 if d["flows"].get(lid, 0) > M.P["eps_rel"] * M.L[lid]["Pmax"]
                 else (-1 if d["flows"].get(lid, 0) < -M.P["eps_rel"] * M.L[lid]["Pmax"] else 0) for d in day]
        nz = [s for s in signs if s != 0]
        if nz and min(nz) < 0 < max(nz):
            rev[lid] = dict(hours_reverse=[h for h, s in enumerate(signs) if s < 0],
                            flow=[round(float(d["flows"].get(lid, 0)), 1) for d in day])
    out["reversals"] = rev
    out["nE_by_hour"] = [d["nE"] for d in day]
    return out


# ---------------------------------------------------------------- один варіант
def run_variant(tag, mc_years=0):
    cfg = gm.default_config()
    if tag == "B": cfg = gm.variant_B(cfg)
    M = gm.Model(cfg)
    log = lambda s: print(f"[{tag}] {s}", flush=True)
    res = dict(variant=tag, counts={k: v for k, v in M.counts().items() if k in ("n", "L", "m")})
    t = time.time(); res["K1"] = k1_analysis(M); res["K1"]["elapsed_s"] = round(time.time() - t, 3)
    t = time.time(); res["K5"] = k5_cutsets(M); res["K5_elapsed_s"] = round(time.time() - t, 3)
    if tag == "B":   # К5 без урахування СЕС g6 як джерела неперервного живлення
        src = [v for v in M.V if M.V[v]["type"] == "G" and v != "g6"]
        res["K5_no_ses"] = k5_cutsets(M, sources=src)
    res["regime"] = regime_summary(M)
    log("перебір станів моделі (порядок <= 2) ...")
    res["M_enum"] = model_enumeration(M, 2, log)
    if mc_years:
        log(f"Монте-Карло {mc_years} років ...")
        mc = M.monte_carlo(mc_years)
        res["M_mc"] = dict(years=mc_years, elapsed_s=mc["elapsed_s"], W_sum=mc["W_sum"], W_sum_se=mc["W_sum_se"],
                           per_consumer=mc["per_consumer"])
    res["wcat"] = {c: M.V[c]["w"] for c in consumers(M)}
    return res


def _jsonable(o):
    if isinstance(o, dict): return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, set, frozenset)): return [_jsonable(v) for v in o]
    try:
        import numpy as np
        if isinstance(o, np.generic): return o.item()
    except Exception:
        pass
    return o


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    mc = int(sys.argv[sys.argv.index("--mc") + 1]) if "--mc" in sys.argv else 0
    tags = ["A", "B"] if which == "all" else [which]
    for tag in tags:
        r = run_variant(tag, mc)
        with open(f"compare_{tag}.json", "w", encoding="utf-8") as f:
            json.dump(_jsonable(r), f, ensure_ascii=False, indent=1)
        print(f"[{tag}] готово -> compare_{tag}.json")
