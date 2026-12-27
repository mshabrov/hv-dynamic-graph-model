# -*- coding: utf-8 -*-
"""
reproduce.py — відтворює всі розрахунки розділу 4 статті одним запуском.

    python3 reproduce.py            # усе, близько 8 хв на двох ядрах
    python3 reproduce.py --no-rts   # без перевірки на IEEE RTS-96 (не потребує сторонніх даних)

Результати записуються в results/, проміжні файли — у work/.
Після завершення запустіть  python3 verify_results.py  — він звіряє ключові числа з таблицями статті.
"""
import os, sys, json, time, shutil
from multiprocessing import Pool

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
RES = os.path.join(ROOT, "results"); WORK = os.path.join(ROOT, "work"); DATA = os.path.join(ROOT, "data")

import graphmodel as gm
import compare_k1_k5 as ck
import sensitivity as sens
import statements_check, n1_all_hours


def save(name, obj):
    with open(os.path.join(RES, name), "w", encoding="utf-8") as f:
        json.dump(ck._jsonable(obj), f, ensure_ascii=False, indent=1)
    print(f"  -> results/{name}", flush=True)


def _compare(tag):
    return ck._jsonable(ck.run_variant(tag, 5000))


def main():
    os.makedirs(RES, exist_ok=True); os.makedirs(WORK, exist_ok=True); os.chdir(WORK)
    t0 = time.time()

    print("[1/6] Порівняння К1 / К5 / модель, варіанти А і Б (перебір станів + 5000 років моделювання)", flush=True)
    with Pool(2) as pool: A, B = pool.map(_compare, ["A", "B"])

    print("[2/6] Контрольний прогін статистичного моделювання, 20 000 років, інші зерна", flush=True)
    mc = gm.Model(gm.default_config()).monte_carlo(20000, seed=777)
    mc_check = dict(years=20000, seed=777, W_sum=mc["W_sum"], W_sum_se=mc["W_sum_se"], per_consumer=mc["per_consumer"])
    save("compare_results.json", dict(A=A, B=B, mc_check_A=mc_check))

    print("[3/6] Критерій N-1: 41 елемент x 24 зрізи", flush=True)
    save("n1_all_hours.json", n1_all_hours.run("A"))

    print("[4/6] Перевірка тверджень 1 і 2", flush=True)
    save("statements_check.json", statements_check.run())

    print("[5/6] Чутливість: таблиці станів для п'яти варіантів, 23 точки, контрольний прогін", flush=True)
    sens.build_all(2)
    out = sens.evaluate()
    out["mc_check"] = sens.mc_check(20000)
    save("sensitivity_results.json", out)

    if "--no-rts" in sys.argv:
        print("[6/6] IEEE RTS-96: пропущено (--no-rts)")
    elif not (os.path.exists(os.path.join(DATA, "case24_ieee_rts.m")) and os.path.exists(os.path.join(DATA, "branch.csv"))):
        print("[6/6] IEEE RTS-96: пропущено, у data/ немає файлів; див. data/README.md")
    else:
        print("[6/6] IEEE RTS-96: граф, формальні перевірки, показники генерувальної частини (200 000 років)", flush=True)
        import rts_benchmark as rb
        save("rts_results.json", rb.run(DATA, 200000))
    print(f"Готово за {time.time() - t0:.0f} с")


if __name__ == "__main__":
    main()
