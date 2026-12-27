# -*- coding: utf-8 -*-
"""
sensitivity.py — аналіз чутливості показників надійності моделі (стаття 1).

Крок 1 (build): таблиці недовідпуску за станами для варіантів А, Б (СЕС 100 МВт при s7)
                і Б з потужністю СЕС 50, 150, 200 МВт. Від nu і r таблиці не залежать.
Крок 2 (eval):  переважування ймовірностей станів для змінених nu і r:
                  - по одному параметру, множники 0,5 / 1,0 / 1,5;
                  - сітка nu0_line x r_T (3 x 3);
                  - крайні поєднання (усі параметри x0,5 і x1,5);
                і порівняння з К5 у тих самих точках.
Крок 3 (mc):    контрольний прогін статистичного моделювання в нестандартній точці.

Запуск:  python3 sensitivity.py build | eval | mc РОКІВ
"""
import sys, json, pickle, copy, time
from multiprocessing import Pool
import graphmodel as gm
import compare_k1_k5 as ck

PARAMS = ["nu0_line", "r_line", "nu_T", "r_T", "nu_V", "r_V"]
LABEL = {"nu0_line": "ν₀ ліній", "r_line": "r ліній", "nu_T": "ν трансформаторів", "r_T": "r трансформаторів",
         "nu_V": "ν вершин", "r_V": "r вершин"}
SES = [50, 100, 150, 200]
CONS = ["c1", "c2", "c3", "c4", "c5", "c6", "c7"]


def make_cfg(tag, scales=None):
    cfg = gm.default_config()
    if tag != "A":
        cfg = gm.variant_B(cfg)
        p = float(tag[1:])
        for v in cfg["vertices"]:
            if v["id"] == "g6": v["Pinst"] = p; v["Pmax"] = p
    for k, s in (scales or {}).items():
        cfg["params"][k] = cfg["params"][k] * s
    return cfg


def build_one(tag):
    M = gm.Model(make_cfg(tag))
    tab = ck.state_table(M, 2)
    with open(f"table_{tag}.pkl", "wb") as f: pickle.dump(tab, f)
    return tag, tab["lp_calls"], tab["elapsed_s"]


def load(tag):
    with open(f"table_{tag}.pkl", "rb") as f: return pickle.load(f)


def point(tabs, tag, scales):
    M = gm.Model(make_cfg(tag, scales))
    r = ck.indices_from_table(tabs[tag], ck.U_map(M))
    k5 = ck.k5_cutsets(M)
    return dict(T={c: r["T"][c] for c in CONS}, W={c: r["W"][c] for c in CONS}, Wsum=r["W_weighted"],
                residual_hours=r["residual_hours"],
                K5_T={c: k5[c]["T"] for c in CONS}, K5_W={c: k5[c]["W"] for c in CONS},
                K5_Wsum=sum(tabs[tag]["w"][c] * k5[c]["W"] for c in CONS))


def pair(tabs, scales, tagB="B100"):
    a = point(tabs, "A", scales); b = point(tabs, tagB, scales)
    order = sorted(CONS, key=lambda c: -a["T"][c])
    return dict(scales=scales, A=a, B=b, rank_T=order,
                dW_c7=b["W"]["c7"] / a["W"]["c7"] - 1, dT_c7=b["T"]["c7"] / a["T"]["c7"] - 1,
                dWsum=b["Wsum"] / a["Wsum"] - 1,
                K5_dW_c7=b["K5_W"]["c7"] / a["K5_W"]["c7"] - 1,
                gap_c7=a["T"]["c7"] - a["K5_T"]["c7"])


def evaluate():
    tabs = {t: load(t) for t in ["A"] + [f"B{p}" for p in SES]}
    out = dict(base=pair(tabs, {}))
    out["oat"] = {p: {str(s): pair(tabs, {p: s}) for s in (0.5, 1.5)} for p in PARAMS}
    out["grid"] = {f"{a}|{b}": pair(tabs, {"nu0_line": a, "r_T": b}) for a in (0.5, 1.0, 1.5) for b in (0.5, 1.0, 1.5)}
    out["all"] = {str(s): pair(tabs, {p: s for p in PARAMS}) for s in (0.5, 1.5)}
    # еластичність W_sum: центральна різниця за множниками 0,5 і 1,5
    base = out["base"]["A"]["Wsum"]
    out["elasticity_Wsum"] = {p: (out["oat"][p]["1.5"]["A"]["Wsum"] - out["oat"][p]["0.5"]["A"]["Wsum"]) / base
                              for p in PARAMS}
    # потужність СЕС при s7
    out["ses_power"] = {str(p): pair(tabs, {}, f"B{p}") for p in SES}
    out["ses_power_extremes"] = {str(p): {str(s): pair(tabs, {q: s for q in PARAMS}, f"B{p}")["dW_c7"] for s in (0.5, 1.5)}
                                 for p in SES}
    with open("sensitivity_results.json", "w", encoding="utf-8") as f:
        json.dump(ck._jsonable(out), f, ensure_ascii=False, indent=1)
    return out


def build_all(processes=2):
    tags = ["A"] + [f"B{p}" for p in SES]
    with Pool(processes) as pool:
        for r in pool.imap_unordered(build_one, tags): print(r, flush=True)


def mc_check(years):
    sc = {"nu0_line": 1.5, "r_T": 1.5}
    M = gm.Model(make_cfg("A", sc))
    mc = M.monte_carlo(years, seed=4242)
    res = dict(scales=sc, years=years, seed=4242, elapsed_s=mc["elapsed_s"], W_sum=mc["W_sum"], W_sum_se=mc["W_sum_se"],
               per_consumer=mc["per_consumer"])
    with open("sensitivity_mc_check.json", "w", encoding="utf-8") as f:
        json.dump(ck._jsonable(res), f, ensure_ascii=False, indent=1)
    return res


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "build":
        build_all()
    elif cmd == "eval":
        t = time.time(); evaluate(); print("ok", round(time.time() - t, 1), "с")
    elif cmd == "mc":
        res = mc_check(int(sys.argv[2]))
        print({c: (round(v["T"], 3), round(v["T_se"], 3)) for c, v in res["per_consumer"].items()},
              round(res["W_sum"], 1), round(res["W_sum_se"], 1), res["elapsed_s"])
