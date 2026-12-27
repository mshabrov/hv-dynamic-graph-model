# -*- coding: utf-8 -*-
"""
n1_all_hours.py — критерій N-1 для всіх 41 елемента фрагмента у 24 зрізах доби (табл. 4 статті).
Для кожного елемента: зрізи з порушенням графової частини (недовідпуск за задачею (10))
і зрізи з порушенням режимної частини (коефіцієнт завантаження понад 1).
"""
import json
import graphmodel as gm


def run(tag="A"):
    cfg = gm.default_config()
    if tag == "B": cfg = gm.variant_B(cfg)
    M = gm.Model(cfg)
    out = {}
    for h in range(24):
        for x in M.n1_scan(h):
            d = out.setdefault(x["element"], dict(graph_hours=[], regime={}))
            if x["short_38"]: d["graph_hours"].append(h)
            if x["overloads"]: d["regime"][str(h)] = {k: float(v) for k, v in x["overloads"].items()}
    viol = [e for e, d in out.items() if d["graph_hours"] or d["regime"]]
    return dict(variant=tag, elements=len(out), violating=viol, per_element=out)


if __name__ == "__main__":
    res = run()
    with open("n1_all_hours.json", "w", encoding="utf-8") as f: json.dump(res, f, ensure_ascii=False, indent=1)
    print(len(res["violating"]), "елементів із", res["elements"], "порушують критерій:", res["violating"])
