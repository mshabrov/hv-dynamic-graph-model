# Динамічна графова модель системи електропостачання високої напруги — код і результати

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25695517.svg)](https://doi.org/10.5281/zenodo.25695517)

Матеріали для відтворення розрахунків статті:

> Суворов В. О., Шабров М. Ю. Динамічна графова модель системи електропостачання високої напруги з урахуванням параметрів її структурних елементів. *Вісник НТУ «ХПІ». Серія: Енергетика: надійність та енергоефективність.*

**Summary (EN).** Code, configurations and results for the paper "Dynamic graph model of a high-voltage power supply system considering the parameters of its structural elements". The model represents a transmission network as a directed multigraph whose slices G(t) change with element states and power-flow direction. The repository reproduces the comparison with a simple-graph approach and the minimal cut set method on a 750/330 kV test fragment, the sensitivity study, and a check against the IEEE RTS-96 generating system. Run `python3 reproduce.py`, then `python3 verify_results.py`.

## Вміст

| Файл | Призначення |
|---|---|
| `graphmodel.py` | Ядро моделі: побудова графа, умови коректності, зрізи, транспортна задача, потокорозподіл, критерій N-1, статистичне моделювання |
| `compare_k1_k5.py` | Простий граф (К1), метод мінімальних перерізів (К5), показники моделі точним перебором станів |
| `n1_all_hours.py` | Критерій N-1 для 41 елемента у 24 зрізах доби |
| `statements_check.py` | Перевірка розрахунком тверджень 1 і 2 |
| `sensitivity.py` | Чутливість до параметрів надійності та потужності СЕС |
| `rts_benchmark.py` | IEEE RTS-96: побудова графа, формальні перевірки, показники генерувальної частини |
| `reproduce.py` | Запуск усіх розрахунків |
| `verify_results.py` | Звірка 35 ключових чисел із таблицями статті |
| `configs/` | Конфігурації тестового фрагмента: варіант А (базовий) і варіант Б (СЕС при підстанції s7) |
| `results/` | Результати, на які спираються таблиці статті |
| `data/` | Місце для сторонніх даних IEEE RTS-96 (див. `data/README.md`) |

## Запуск

```
pip install -r requirements.txt
sh fetch_rts_data.sh          # лише для перевірки на IEEE RTS-96
python3 reproduce.py          # близько 6 хв на двох ядрах
python3 verify_results.py     # 35 перевірок, код завершення 0
```

Без сторонніх даних: `python3 reproduce.py --no-rts`.

Зерна генераторів випадкових чисел зафіксовано в коді, тому результати відтворюються точно. Перевірено з Python 3.13, NumPy 2.5.3, SciPy 1.18.1.

## Відповідність результатів таблицям статті

| Таблиця статті | Файл результатів | Ключі |
|---|---|---|
| Табл. 4. Критерій N-1 за 24 зрізами | `results/n1_all_hours.json`, `results/compare_results.json` | `per_element`; `A.K1`, `A.K5` |
| Табл. 5. Показники вузлів навантаження | `results/compare_results.json` | `A.K5`, `A.M_enum`, `mc_check_A` |
| Табл. 6. Ефект СЕС у радіальному вузлі | `results/sensitivity_results.json` | `ses_power` |
| Твердження 1 і 2 | `results/statements_check.json` | `statement_1`, `statement_2` |
| Чутливість ±50 % | `results/sensitivity_results.json` | `oat`, `grid`, `all`, `elasticity_Wsum` |
| IEEE RTS-96 | `results/rts_results.json` | `graph`, `exact`, `mc`, `published` |

## Обмеження

Тестовий фрагмент умовний і не відповідає реальній мережі. Добові профілі навантаження, СЕС і температури відповідають одній літній добі. Допустимі перетоки за стійкістю, максимальні навантаження вузлів і ваги споживачів задано авторами для фрагмента. Параметри повної втрати вузла прийнято за даними про секції шин із публікації IEEE Reliability Test System (1979) і є оцінкою зверху. Перевірка на IEEE RTS-96 охоплює лише генерувальну частину системи; пропускну здатність і відмови гілок у розрахунку показників не враховано.

## Використання ШІ

Програми побудови графа та розрахунку показників надійності розроблено з використанням Claude (Anthropic). Автори несуть повну відповідальність за їх зміст.

## Ліцензія і цитування

Код поширюється за ліцензією MIT (файл `LICENSE`), конфігурації та результати — за ліцензією CC BY 4.0. Відомості для цитування — у файлі `CITATION.cff`.

Репозиторій: https://github.com/mshabrov/hv-dynamic-graph-model

Архів у Zenodo:

- версія 1.0.0, на яку посилається стаття: https://doi.org/10.5281/zenodo.25695518
- усі версії: https://doi.org/10.5281/zenodo.25695517

Рекомендований запис для цитування:

> Suvorov V., Shabrov M. Dynamic graph model of a high-voltage power supply system: code and results. Version 1.0.0. Zenodo, 2026. https://doi.org/10.5281/zenodo.25695518
