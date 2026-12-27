# -*- coding: utf-8 -*-
"""
statements_check.py — перевірка розрахунком двох тверджень розділу 4 статті.

Твердження 1. Зважений недовідпуск за транспортною задачею (10) не перевищує зваженого
  недовідпуску за будь-якого режиму, допустимого за моделлю постійного струму.
  Перевірка: для нормального стану і всіх одиничних відмов у чотирьох зрізах доби порівнюється
  розв'язок (10) з оптимальним вимкненням навантаження за моделлю постійного струму.

Твердження 2. Якщо пропускна здатність дуг і потужність джерел не обмежують відпуску, то
  недовідпуск споживача дорівнює нулю тоді й лише тоді, коли в мультиграфі доступних елементів
  існує шлях від джерела до цього споживача.
  Перевірка: усі одиничні й подвійні відмови фрагмента, варіанти А і Б.
"""
import itertools, json
import numpy as np
from scipy.optimize import linprog
import graphmodel as gm
import compare_k1_k5 as ck


def dc_weighted_shortfall(M, Pg_av, Pc, Pm, failed):
    """Мінімальний зважений недовідпуск за моделлю постійного струму (баланс, межі, f = (th_a - th_b)/X)."""
    V = [v for v in M.vid if v not in failed]
    edges = [(lid, a, b) for (lid, a, b) in M.phys_edges() if lid not in failed and a not in failed and b not in failed]
    G = [v for v in V if M.V[v]["type"] == "G"]; C = [v for v in V if M.V[v]["type"] == "L"]
    nv, ne = len(V), len(edges); idx = {v: i for i, v in enumerate(V)}
    n = nv + ne + len(G) + len(C)
    c = np.zeros(n)
    for j, cc in enumerate(C): c[nv + ne + len(G) + j] = -M.V[cc]["w"]
    Aeq, beq = [], []
    for v in V:
        row = np.zeros(n)
        for k, (lid, a, b) in enumerate(edges):
            if a == v: row[nv + k] -= 1
            if b == v: row[nv + k] += 1
        if v in G: row[nv + ne + G.index(v)] += 1
        if v in C: row[nv + ne + len(G) + C.index(v)] -= 1
        Aeq.append(row); beq.append(0.0)
    for k, (lid, a, b) in enumerate(edges):
        row = np.zeros(n); row[nv + k] = M.L[lid]["X"]; row[idx[a]] = -1; row[idx[b]] = 1
        Aeq.append(row); beq.append(0.0)
    bounds = ([(None, None)] * nv + [(-Pm[l], Pm[l]) for (l, a, b) in edges] + [(0, Pg_av[g]) for g in G]
              + [(0, Pc[cc]) for cc in C])
    r = linprog(c, A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=bounds, method="highs")
    assert r.status == 0, r.message
    y = r.x[nv + ne + len(G):]
    lost = sum(M.V[cc]["w"] * Pc[cc] for cc in M.vid if M.V[cc]["type"] == "L" and cc in failed)
    return sum(M.V[cc]["w"] * (Pc[cc] - y[j]) for j, cc in enumerate(C)) + lost


def statement_1(hours=(2, 13, 18, 20)):
    M = gm.Model(gm.default_config())
    els = ck.elements(M); cons = ck.consumers(M)
    n = viol = strict = 0; mx = 0.0
    for h in hours:
        (Pg, Pc, Pg_av) = M.dispatch(h); Pm = M.pmax_t(h, True)
        for F in [()] + [(x,) for x in els]:
            served, _ = M.supply(Pg_av, Pc, Pm, frozenset(F))
            wt = sum(M.V[c]["w"] * (Pc[c] - served[c]) for c in cons)
            wd = dc_weighted_shortfall(M, Pg_av, Pc, Pm, set(F))
            n += 1
            if wt > wd + 1e-6: viol += 1
            if wd > wt + 1e-6: strict += 1; mx = max(mx, wd - wt)
    return dict(hours=list(hours), states=n, violations=viol, states_dc_strictly_larger=strict, max_difference=mx)


def statement_2(tag):
    cfg = gm.default_config()
    if tag == "B": cfg = gm.variant_B(cfg)
    M = gm.Model(cfg)
    els = ck.elements(M); cons = ck.consumers(M)
    G = [v for v in M.V if M.V[v]["type"] == "G"]; pe = M.phys_edges()

    def reach(failed):
        adj = {v: set() for v in M.V if v not in failed}
        for (lid, a, b) in pe:
            if lid in failed or a in failed or b in failed: continue
            adj[a].add(b); adj[b].add(a)
        seen, st = set(), [s for s in G if s not in failed]
        while st:
            x = st.pop()
            if x in seen: continue
            seen.add(x); st.extend(adj[x])
        return seen
    big = {l: 1e7 for l in M.L}; Pg = {g: 1e6 for g in G}; Pc = {c: 100.0 for c in cons}
    states = [()] + [(x,) for x in els] + list(itertools.combinations(els, 2))
    mism = short = 0
    for F in states:
        fs = frozenset(F)
        served, _ = M.supply(Pg, Pc, big, fs)
        r = reach(set(F))
        for c in cons:
            ok = Pc[c] - served[c] < 1e-6
            conn = (c in r) and (c not in fs)
            if ok != conn: mism += 1
            if not ok: short += 1
    return dict(variant=tag, states=len(states), pairs=len(states) * len(cons), pairs_with_shortfall=short, mismatches=mism)


def run():
    return dict(statement_1=statement_1(), statement_2=[statement_2("A"), statement_2("B")])


if __name__ == "__main__":
    res = run()
    with open("statements_check.json", "w", encoding="utf-8") as f: json.dump(res, f, ensure_ascii=False, indent=1)
    print(json.dumps(res, ensure_ascii=False, indent=1))
