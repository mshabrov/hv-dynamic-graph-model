# -*- coding: utf-8 -*-
"""
verify_results.py — звіряє результати з results/ з числами, наведеними в статті.
Кожен рядок: що перевіряється, отримане значення, очікуване значення, допуск.
Код завершення 0, якщо всі перевірки пройдено.
"""
import os, sys, json

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
fails = []; n = 0


def load(name):
    p = os.path.join(RES, name)
    return json.load(open(p, encoding="utf-8")) if os.path.exists(p) else None


def check(label, got, want, tol=0.0):
    global n
    n += 1
    ok = (abs(got - want) <= tol) if isinstance(want, (int, float)) and not isinstance(want, bool) else (got == want)
    print(f"{'OK  ' if ok else 'FAIL'} {label}: {got} (очікувано {want}{' ± ' + str(tol) if tol else ''})")
    if not ok: fails.append(label)


c = load("compare_results.json")
if c:
    A, B = c["A"], c["B"]; e, k = A["M_enum"], A["K5"]
    print("--- Таблиця 5: показники вузлів, варіант А")
    for node, t5, tm in (("c1", 0.507, 0.506), ("c4", 0.507, 0.530), ("c6", 1.380, 0.310), ("c7", 3.746, 3.835)):
        check(f"T({node}), метод перерізів", round(k[node]["T"], 3), t5, 0.0005)
        check(f"T({node}), модель", round(e["T"][node], 3), tm, 0.0005)
    check("W_Σ зважений, модель", round(e["W_weighted"], 1), 1658.5, 0.05)
    check("W_Σ зважений, метод перерізів", round(sum(A["wcat"][x] * k[x]["W"] for x in A["wcat"]), 1), 1650.8, 0.05)
    check("W_Σ, моделювання 20 000 років", round(c["mc_check_A"]["W_sum"], 1), 1660.9, 0.05)
    print("--- Таблиця 6: ефект СЕС 100 МВт")
    check("ΔW(c7), модель, %", round(100 * (B["M_enum"]["W"]["c7"] / e["W"]["c7"] - 1), 1), -23.1, 0.05)
    check("ΔT(c7), модель, %", round(100 * (B["M_enum"]["T"]["c7"] / e["T"]["c7"] - 1), 1), -0.8, 0.05)
    check("ΔW(c7), метод перерізів, %", round(100 * (B["K5"]["c7"]["W"] / k["c7"]["W"] - 1), 1), -86.5, 0.05)
    check("W_Σ, варіант Б", round(B["M_enum"]["W_weighted"], 1), 1547.6, 0.05)
    print("--- Простий граф К1")
    check("ребер простого графа", A["K1"]["edges_simple"], 23)
    check("зв'язків, позначених мостами", sum(1 for v in A["K1"]["link_flag"].values() if v), 20)

n1 = load("n1_all_hours.json")
if n1:
    print("--- Таблиця 4: критерій N-1")
    check("елементів, що порушують критерій", len(n1["violating"]), 12)
    check("зрізів із перевантаженням після відмови l3", len(n1["per_element"]["l3"]["regime"]), 15)
    check("макс. завантаження l9 після відмови l3", round(max(v.get("l9", 0) for v in n1["per_element"]["l3"]["regime"].values()), 2), 1.09, 0.005)
    check("зрізи з дефіцитом після відмови g2", n1["per_element"]["g2"]["graph_hours"], [18])

st = load("statements_check.json")
if st:
    print("--- Твердження 1 і 2")
    check("твердження 1: порушень нерівності", st["statement_1"]["violations"], 0)
    for s in st["statement_2"]:
        check(f"твердження 2, варіант {s['variant']}: розбіжностей", s["mismatches"], 0)

sv = load("sensitivity_results.json")
if sv:
    print("--- Чутливість")
    pts = [sv["base"]] + [d[x] for d in sv["oat"].values() for x in d] + list(sv["grid"].values()) + list(sv["all"].values())
    check("ΔW(c7) від СЕС 100 МВт, найменший ефект, %", round(100 * max(p["dW_c7"] for p in pts), 1), -20.4, 0.05)
    check("ΔW(c7) від СЕС 100 МВт, найбільший ефект, %", round(100 * min(p["dW_c7"] for p in pts), 1), -24.6, 0.05)
    for P, w in (("50", -11.6), ("150", -33.7), ("200", -38.4)):
        check(f"ΔW(c7), СЕС {P} МВт, %", round(100 * sv["ses_power"][P]["dW_c7"], 1), w, 0.05)

r = load("rts_results.json")
if r:
    print("--- IEEE RTS-96")
    check("вершин графа", r["graph"]["n"], 73); check("дуг графа", r["graph"]["arcs"], 125)
    check("порушень умов коректності", len(r["graph"]["check"]), 0)
    check("тривалість дефіциту, точний розрахунок, год/рік", round(r["exact"]["LOLH_hours"], 5), 9.39418, 0.00001)
    check("недовідпущена енергія, точний розрахунок, МВт·год/рік", round(r["exact"]["EUE_MWh"], 1), 1176.3, 0.05)
    check("тривалість дефіциту, моделювання, год/рік", round(r["mc"]["LOLH_hours"][0], 2), 9.38, 0.005)
else:
    print("--- IEEE RTS-96: results/rts_results.json відсутній, перевірку пропущено")

print(f"\nПеревірок: {n}, не пройдено: {len(fails)}")
sys.exit(1 if fails else 0)
