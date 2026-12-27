# Дані IEEE RTS-96

Сторонні файли даних до репозиторію не включено. Для перевірки на IEEE RTS-96 покладіть у цю теку два файли:

| Файл | Джерело | Що з нього береться |
|---|---|---|
| `case24_ieee_rts.m` | https://raw.githubusercontent.com/MATPOWER/matpower/master/data/case24_ieee_rts.m | схема, блоки, навантаження вузлів, пропускна здатність гілок |
| `branch.csv` | https://raw.githubusercontent.com/GridMod/RTS-GMLC/master/RTS_Data/SourceData/branch.csv | інтенсивності відмов і тривалості ремонту гілок (зона 1) |

Завантажити обидва можна командою `sh fetch_rts_data.sh` з кореня репозиторію.

Графік навантаження (таблиці 2–4 RTS-96) і параметри генерувальних блоків записано в `rts_benchmark.py`.
