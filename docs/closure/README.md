# Gardenia · Финальный аудит цикла 1

**Рекомендация от 13.12.2026 — принять численный эксперимент с оговорёнными ограничениями.** Формальное решение команды ожидается. [Проект акта](GDN-C01-CLOSURE.md) · [Научный итог](GDN-C01-SCIENCE-REPORT.md) · [Рабочая физика](GDN-C01-PHYS-FINAL.md) · [H5](GDN-C01-H5.md) · [Открытые вопросы](GDN-C01-UNCERTAINTIES.md)

## Протокол

Проверенная чистая копия [44cf9e7](https://github.com/nsdmlk/Gardenia/commit/44cf9e7322fabaee5c5a24e0e8957a8922922b8d), Windows, CPython 3.12.13, requirements-lock.txt. Первоначальный запуск напрямую из src на системном Python 3.14 без установки пакета дал 27 отказов из-за отсутствующих метаданных. После установки в отдельное окружение согласно проекту прошли [167 тестов цикла 1](evidence/pytest.txt) и отдельно 8 контрольных тестов ТЗ. Второй цикл исключён. Код модели не менялся.

|Этап|Проверка|Результат|
|---|---|---|
|[1А](GDN-C01-1A-ACCEPTANCE.md)|[Синтетические пары и сходимость](evidence/1a/acceptance_report.md)|Отношения 2 и 1, 52/52 события. Максимальное относительное отклонение времени 2,02·10⁻⁹|
|[1Б](../GDN-C01-1B-REPORT.md)|[Серия](evidence/study/table2_comparison.csv), [сходимость](evidence/study/convergence.csv)|10/10 в 5%, 34 попытки без отказов|
|[1В](GDN-C01-1C-ACCEPTANCE.md)|[Сводка](evidence/extended/summary.json), [60 пар](evidence/extended/table2_comparison.csv)|120/120 событий. Программные критерии выполнены|
|H5|[Данные](H5.csv)|346 применимых изменений, 14 вне области, 10 исходных точек|

## Повторение

Использовать чистую копию и пустые каталоги вывода. Для точного воспроизведения исходного SHA взять ревизию выше. Для новых скриптов аудита использовать коммит пакета, в котором код src и конфигурации те же. Команды для Bash из корня с активированным окружением 3.12. В Windows допустимы эквивалентные команды PowerShell.

~~~bash
python -m pip install -r requirements-lock.txt
python -m pip install --no-deps --no-build-isolation -e .
mkdir -p results/acceptance_1a
set -o pipefail
python -m pytest -q tests --ignore-glob='*test_environment*.py' | tee results/acceptance_1a/pytest.log
python -m gardenia.cli run --config configs/synthetic_pair.yaml --out results/acceptance_1a/linear
python -m gardenia.cli run --config configs/synthetic_exponential.yaml --out results/acceptance_1a/exponential
python -m gardenia.cli convergence --config configs/synthetic_pair.yaml --out results/acceptance_1a/convergence_linear
python -m gardenia.cli convergence --config configs/synthetic_exponential.yaml --out results/acceptance_1a/convergence_exponential
python scripts/acceptance_1a.py --out results/acceptance_1a
python -m gardenia.cli mre-study --config configs/mre_pair.yaml --out results/final-mre-study
python -m gardenia.cli mre-extended --config configs/mre_pair.yaml --out results/final-mre-extended
(cd docs/TZ_v1.2/Gardenia_C01_v1.2 && python -m pytest -q tests && python cycle1_mre.py --out ../../../results/reference_final)
python docs/closure/h5.py
python docs/closure/verify.py
~~~

verify.py проверяет опубликованные CSV, метаданные и базовые точки H5. Новые выгрузки находятся в results и не заменяют доказательства аудита автоматически. В evidence сохранены таблицы и метаданные, без всех графиков и индивидуальных траекторий 1Б/1В. Для TCV использованы команды из папок 019–024 в отдельных копиях. Аудит проверяет численные вычисления от готовых входов, без независимой верификации исходных диагностик.
