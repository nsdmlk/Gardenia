# Gardenia — приёмочные материалы этапа 1А

| Поле | Значение |
|---|---|
| SHA реализации | `44cf9e7322fabaee5c5a24e0e8957a8922922b8d` |
| Checkout во всех четырёх запусках | `git_dirty: false` |
| Python | 3.12.13 |
| Версии | `{"gardenia": "0.1.0", "numpy": "2.3.5", "scipy": "1.17.0", "matplotlib": "3.10.7", "PyYAML": "6.0.3"}` |
| Установка | `requirements-lock.txt`, новое окружение Python 3.12 |
| Решатель | RK45; фактические настройки и nfev — в metadata.json и convergence.csv |
| Тесты | 167 passed in 95.02s (0:01:35); полный журнал: [pytest.log](pytest.log) |
| CI | Локальный запуск; ссылка на CI этой ревизии публикуется отдельно в PR. |

Я повторил синтетические эксперименты на указанной чистой ревизии и проверил первичные файлы.
Результаты относятся к численному ядру; физическая корректность MRE и эффективность RL здесь не проверяются.

| Пара | s_A | s_B | R | Максимальная ошибка базовой траектории, м | Максимальная относительная ошибка события в серии |
|---|---:|---:|---:|---:|---:|
| linear | 8.000000000000002 | 3.999999999999999 | 2.000000000000001 | 3.81639e-17 | 1.88738e-15 |
| exponential | 4.605170186419111 | 4.605170186419111 | 1 | 9.73534e-12 | 2.01505e-09 |

Обе серии содержат по 26 строк (13 конфигураций × 2 сценария); все 52 события достигнуты, отказов нет.
Проверены независимые изменения rtol, atol_m, max_step_norm, output_points и совместное уточнение.
Все первичные результаты находятся в соседних каталогах linear, exponential, convergence_linear и convergence_exponential.

## Команды воспроизведения

После установки из README выполнить из корня чистого checkout; каталоги результатов должны быть новыми:

```bash
mkdir -p results/acceptance_1a
set -o pipefail
python -m pytest -q 2>&1 | tee results/acceptance_1a/pytest.log
python -m gardenia.cli run --config configs/synthetic_pair.yaml --out results/acceptance_1a/linear
python -m gardenia.cli run --config configs/synthetic_exponential.yaml --out results/acceptance_1a/exponential
python -m gardenia.cli convergence --config configs/synthetic_pair.yaml --out results/acceptance_1a/convergence_linear
python -m gardenia.cli convergence --config configs/synthetic_exponential.yaml --out results/acceptance_1a/convergence_exponential
python scripts/acceptance_1a.py --out results/acceptance_1a
```

Материалы подготовлены для ревью; решение о формальном закрытии 1А принимает ревьюер.
