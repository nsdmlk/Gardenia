# Developer guide

[← Project overview](../README.md)

Installation, model interfaces, numerical checks and acceptance artifacts. Run all commands from the repository root.

## Numerical Core of Stage 1A

The current software work follows the [TZ v1.2](TZ_v1.2/Gardenia_C01_v1.2/Gardenia_Cycle_01_Independent_Developer_TZ_v1.2.md).
A synthetic experiment `GDN-C01-SYNTH-001` and an exponential trajectory check have been implemented.
Stage 1B implements the working magnetic-island model below. Stage 1C (1В) is planned; scientific acceptance is separate from software checks.

### Installation

The supported version is **Python 3.12**. Exact versions of direct and transitive dependencies are located in `requirements-lock.txt`.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-lock.txt
python -m pip install --no-deps --no-build-isolation -e .
python -m pytest -q
```

On Windows, the environment is activated with the command `.venv\Scripts\activate`.
Installation downloads dependencies. Computations are performed locally on CPU, and plots are built via Agg.

### Architecture

```mermaid
flowchart LR
    YAML["YAML"] --> Config["config.py — input validation"]
    Config --> Experiment["experiment.py — launch and convergence"]
    Model["ScalarModel — derivative dw/ds"] --> Solver["solvers.py — RK45 and event"]
    Experiment --> Solver
    Solver --> Result["SolveResult — trajectory and status"]
    Result --> Metrics["metrics.py — times and ratio"]
    Result --> Plot["plotting.py — Agg plot"]
    Metrics --> Files["CSV / JSON / YAML / PNG"]
    Plot --> Files
```

| File | Responsibility |
|---|---|
| `physics/base.py` | Contract `model(s, w) -> dw_ds` |
| `physics/synthetic.py` | Linear decay, exponential, constant state, and growth; analytical references |
| `solvers.py` | Settings, value validation, RK45, descending terminal event, and solution sampling |
| `validation.py` | Validation of numerical scalars for type, finiteness, and sign |
| `config.py` | Safe YAML loading, field validation, and explicit model registry |
| `references.py` | Optional analytical evidence; independent event and trajectory callbacks |
| `metrics.py` | Statuses, event times, A/B ratio, and error relative to analytics |
| `experiment.py` | Paired runs, independent convergence series, export, and metadata |
| `plotting.py` | Trajectory plot with threshold and events |
| `cli.py` | Commands `run` and `convergence`, exit codes |

### Running Experiments

From the repository root after installation:

```bash
python -m gardenia.cli run --config configs/synthetic_pair.yaml --out results/synthetic_pair
python -m gardenia.cli run --config configs/synthetic_exponential.yaml --out results/synthetic_exponential
python -m gardenia.cli convergence --config configs/synthetic_pair.yaml --out results/convergence_linear
python -m gardenia.cli convergence --config configs/synthetic_exponential.yaml --out results/convergence_exponential
```

Each run requires a new result directory. To repeat, choose a different `--out` path.
Two competing runs into the same directory are resolved by atomic directory creation — only the first continues.

| Experiment | Analytical result |
|---|---|
| Linear pair | `s_A = 8`, `s_B = 4`, `R = 2` |
| Exponential | For both control trajectories `s* = 2 ln(10) ≈ 4.605170186`, `R = 1` |

A regular run saves `config_resolved.yaml`, `trajectory_A.csv`, `trajectory_B.csv`,
`metrics.json`, `metadata.json`, and `trajectories.png`.
A convergence series saves the configuration, `convergence.csv`, and metadata.
One of `rtol`, `atol_m`, `max_step_norm`, the number of output points is varied; a joint exact run is added.
The CSV includes individual times, analytical trajectory errors, the A/B ratio, and all settings.

### Contract and Error Handling

```python
from gardenia import SolverSettings, solve
from gardenia.physics.synthetic import ConstantDecay

settings = SolverSettings(w0_m=0.09, w_stop_m=0.01, s_end=20)
result = solve(ConstantDecay(k=0.01), settings)
print(result.status, result.stop_s)
```

| Situation | Result |
|---|---|
| Threshold reached | `event_reached`, time and last point taken from the SciPy event |
| Horizon reached | `horizon_reached`, `stop_s = None`, CLI exits with code 0 |
| Integrator failure | `solver_failed`, diagnostics and trajectory only on the available interval; CLI returns 1 |
| Model exception or invalid derivative | `solver_failed`; the known initial point and message are saved, since SciPy does not return a partial solution when a callback raises |
| Invalid inputs | `ValueError` before integration; CLI returns 1 |
| No event for A/B | Ratio and its error are recorded as JSON `null` with an explanation |

Time `s` is dimensionless, `w` and `atol_m` are specified in meters. The number of output points controls only the sampling of the completed solution.
YAML accepts one of the names `max_step_s` or `max_step_norm`; the saved configuration uses `max_step_norm`.
Both fields simultaneously, unknown fields, and duplicate keys are rejected.
Tolerances below the internal SciPy bound for `rtol` are raised to `100 * eps`; the actual value is recorded in the result.
Synthetic functions are also defined for negative trial states of RK45.

Metadata contains versions, UTC time, method, actual settings, and the number of derivative evaluations.
Git commit and the modified-checkout flag are saved when Git is available.
`run_status=running` denotes an incomplete export; final values are `complete` or `solver_failed`.

### Модель без аналитического решения (CR-001)

Полный конвейер принимает фабрику модели через `ProgrammaticScenario`. Контракт модели —
только `__call__(s, w) -> float`. Для каждого расчёта создаётся новый экземпляр.

```python
from gardenia.config import ExperimentConfig, ProgrammaticScenario
from gardenia.experiment import run_experiment, run_convergence
from gardenia.solvers import SolverSettings

class Decay:
    def __init__(self, k):
        self.k = k

    def __call__(self, s, w):
        return -self.k

config = ExperimentConfig(
    experiment_id="RHS-ONLY",
    solver=SolverSettings(w0_m=0.09, w_stop_m=0.01, s_end=20),
    scenarios={
        "A": ProgrammaticScenario("decay", {"k": 0.01}, factory=Decay),
        "B": ProgrammaticScenario("decay", {"k": 0.02}, factory=Decay),
    },
)
run_experiment(config, "results/rhs_only")
run_convergence(config, "results/rhs_only_convergence")
```

| Случай | Поведение |
|---|---|
| Эталон не передан | Времена, отношение A/B, статусы и экспорт доступны; сравнительные поля — `null` в JSON и пустые ячейки CSV |
| Эталон передан | `AnalyticalReference(event_time=..., trajectory=...)` из `gardenia.references`; каждый callback необязателен, объект передаётся как `reference=` сценария |
| Неверный эталон | Исключение callback распространяется; неконечное/неположительное время или некорректный массив траектории вызывают `ValueError`; это не отсутствие эталона |
| Штатный синтетический YAML | Адаптер `Scenario.build_reference()` предоставляет прежнюю аналитику автоматически |

Callback `event_time(w0, w_stop)` возвращает положительное время или `None`, если события нет.
Callback `trajectory(s_array, w0)` возвращает конечный массив ширин той же формы, в метрах.
`ScalarModel` и RK45 не зависят от этих callbacks. Обнаружение аналитических методов у пользовательской модели не выполняется.

В сохранённой конфигурации программного сценария записываются имя модели, параметры и `source: python_api`.
Это описание запуска: для повторения требуется тот же Python-код фабрики и явное создание конфигурации.
YAML не загружает фабрики или callbacks, а `load_config` отклоняет такие записи; реестр YAML остаётся синтетическим.
Конфигурация MRE реализована отдельно для этапа 1Б; см. раздел ниже.

### Review Checks

| TZ Tests | File |
|---|---|
| T01–T07, T09–T13; custom model and integrator step failure | `tests/test_solvers.py` |
| YAML validation and compatibility with the original config | `tests/test_config.py` |
| T08, T13–T15; export, CLI, result protection, and convergence series | `tests/test_experiments.py` |
| CR01-T01–T03; модель без аналитики, частичные эталоны и их ошибки | `tests/test_optional_references.py` |

CR01-T04 проверяется повтором существующих тестов синтетики; допуски T01–T15 сохранены.

### Первичные материалы приёмки (CR-002)

Workflow `.github/workflows/tests.yml` устанавливает закреплённые зависимости на Python 3.12,
проверяет чистоту checkout и тестирует конкретный SHA ветки PR (не временный merge-коммит).
Затем выполняет два базовых запуска и две серии сходимости, проверяет файлы скриптом
`scripts/acceptance_1a.py` и публикует artifact `acceptance-1a-<SHA>` со сроком хранения 90 дней.

В [GitHub Actions](https://github.com/nsdmlk/Gardenia/actions/workflows/tests.yml) выберите успешный запуск нужного SHA,
затем **Artifacts → acceptance-1a-\<SHA\>**. Архив содержит 18 первичных файлов,
`pytest.log` и `acceptance_report.md` со сводкой, SHA, окружением, командами и ссылкой на CI.
Скачивание артефакта может требовать входа в GitHub. До истечения срока хранения сохраните архив для долгосрочной приёмки.

Локальное воспроизведение: используйте отдельный чистый checkout зафиксированного коммита и новое окружение
Python 3.12, установите зависимости по разделу «Installation». В Bash/Zsh выполните:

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

Новые каталоги обязательны. Валидатор требует `git_dirty: false`, совпадение SHA и версий,
согласованность CSV/JSON, 26 строк каждой серии и выполнение допусков из CR-002.
Результаты остаются вне Git; формальное закрытие 1А — решение ревьюера по материалам, а не автоматический статус тестов.

## Этап 1Б — магнитный остров (MRE)

Реализация следует [ТЗ v1.2, §§11–13](TZ_v1.2/Gardenia_C01_v1.2/Gardenia_Cycle_01_Independent_Developer_TZ_v1.2.md).
Рабочая модель реализована независимо: production-код не импортирует контрольный `cycle1_mre.py`.
Сравниваются A (фиксированный профиль ECCD) и B (профиль зависит от текущей полной ширины W).

```mermaid
flowchart LR
    YAML["mre_pair.yaml"] --> Model["MRE: геометрия, профили, три вклада"]
    Model --> Adapter["Численное продолжение F(Wstop)"]
    Adapter --> RK["Общий RK45 из 1А"]
    Model --> Quad["Квадратура 1/−F с разбиением"]
    RK --> Compare["Времена, 10 пар, альтернативы, сходимость"]
    Quad --> Compare
    Data["Таблица 2: неизменные исходные данные"] --> Compare
    Compare --> Export["CSV, JSON, YAML, PNG, отчёт"]
```

| Компонент | Назначение |
|---|---|
| `physics/mre.py` | Физическая RHS, диагностика, явно отдельное численное продолжение, квадратура |
| `mre_config.py` | Строгая конфигурация мгновенного центрированного опыта 1Б |
| `mre_experiment.py` | Основная серия, три альтернативы, сходимость, свободная ветвь и отчёт |
| `data/table2.csv` | Копия исходной таблицы из комплекта v1.2; SHA-256 сохраняется в метаданных |
| `tests/test_mre.py` | M01–M07, сравнение с контрольными результатами, экспорт и недопустимые входы |

После установки по разделу Installation:

```bash
python -m gardenia.cli run --config configs/mre_pair.yaml --out results/mre_control
python -m gardenia.cli mre-study --config configs/mre_pair.yaml --out results/acceptance_1b
python -m pytest -q
```

`run` сохраняет пару с диагностическими столбцами: j₀, d, I_CD, η_CD, перекрытие,
три вклада D (м⁻¹) и dW/ds. В метаданных — конвенции, версия модели/данных,
SHA исходной таблицы, настройки, nfev и число пробных вызовов продолжения.
Во всех результатах s безразмерно, W в метрах; τᵣ и времена в секундах — null.

| Результат `mre-study` | Содержание |
|---|---|
| `control/` | Контроль W₀=0.1247 м, порог 0.001 м |
| `pairs/` | Траектории, графики, конфигурации и диагностика всех 40 пар |
| `table2_comparison.csv` | 10 основных пар при нулевом смещении и мгновенном включении |
| `alternatives.csv` | База + три альтернативы ε/Lq/Lp/C_I, 40 пар вместе с базой |
| `convergence.csv` | 17 конфигураций × 2 сценария: отдельные rtol, atol, max_step, Wstop и joint_fine |
| `free_rhs.csv`, `free_trajectory.csv` | Свободная ветвь без ECCD; отдельная научная диагностика |
| `ratios.png`, `summary.json`, `report.md` | Сравнение с публикацией, численные критерии, ограничения и происхождение |

Для квадратуры проверяется F<0 на 2049 узлах каждого непрерывного интервала и в узлах интегрирования.
Это численная диагностика возможных равновесий; при неубывающей ветви эталон явно недоступен.
Интеграл разбивается при W=2d(W), разрыв η не сглаживается. Пробные W ниже порога получают F(Wstop)
только в адаптере; физическая RHS не вызывается при W≤0. Состояние траектории не обрезается.

Численная приёмка проверяет ошибку каждого времени RK45/quad ≤1e−5 для основной серии и base/joint_fine.
M06 дополнительно сравнивает отношения с отдельным контрольным расчётом в допуске 2e−5.
Чувствительность отношения к порогам 0.002–0.0001 м отмечается отдельным флагом при превышении 0.5%.
Согласие с публикацией и попадание в 5% не используются для подгонки коэффициентов и не являются критерием программного успеха.
При численном отказе или невыполнении численных критериев `mre-study` возвращает ненулевой код;
пропуски сохраняются как null/пустые ячейки, не заменяются горизонтом или нулём.

Ориентир квадратуры рабочей модели: s_A≈0.0111885566691, s_B≈0.00697954564173, R≈1.60304943093.
Опубликованное отношение 11.432/7.067≈1.61765954436 — отдельная метрика сравнения.
Параметры local/unit_m/C_I=1 остаются рабочими конвенциями. Согласие на исходной серии,
использованной при выборе конвенций, не является независимой валидацией реальной плазмы.

CI выполняет тесты 1А/1Б и публикует `acceptance-1b-<SHA>` с результатами и журналом pytest (90 дней).
Конфигурация 1Б намеренно не включает секундную калибровку и задержку. Команда 1В ниже
использует те же физические параметры и настройки решателя, с отдельным протоколом калибровки.
RL не входит в цикл 1.


## Этап 1В: смещения, задержки и шкала времени

```bash
python -m gardenia.cli mre-extended --config configs/mre_pair.yaml --out results/acceptance_1c
python -m pytest tests/test_mre_extended.py -q
```

```mermaid
flowchart LR
    A["Контроль A: квадратура"] --> T["Одна τ_cal для всей серии"]
    T --> S["s_on = задержка / τ_cal"]
    S --> F["Свободная ветвь до s_on"]
    F --> E{"Порог уже достигнут?"}
    E -->|да| B["event_before_on; t_post = null"]
    E -->|нет| C["Активная ветвь; непрерывный W"]
    C --> M["t_post — основная; t_event — диагностика"]
    M --> R["60 пар, 6 групп, сходимость, отчёт"]
```

| Компонент | Назначение |
|---|---|
| `switching.py` | Два вызова существующего RK45, перевод локального времени в глобальное, один экземпляр точки стыка |
| `mre_extended.py` | Единственная калибровка, 60 пар, обе метрики времени, агрегаты и экспорт |
| `tests/test_mre_extended.py` | M08–M12, 120 времён из контрольного CSV, отказы и отсутствие события |

Физическая RHS и решатель 1А не изменены. Команда использует рабочую физику по умолчанию
и W_stop=1 мм; другая физическая конфигурация или порог отклоняются до расчёта калибровки.
`config_resolved.yaml` сохраняет исходную конфигурацию модели; калибровка времени 1В находится
в `calibration.json`, метаданных и метриках каждой попытки. τ_cal=11.432/s_A_quad для
W₀=0.1247 м; она вычисляется один раз и остаётся общей, включая серию сходимости.
Никакие данные B, смещений или задержек не участвуют в калибровке.

| Выходной файл | Что проверить |
|---|---|
| `table2_comparison.csv` | 60 уникальных пар; 120 статусов; исходные t_pub; t_event и t_post; signed errors; флаг калибровочной точки |
| `groups.csv` | 6 групп, 20 попыток в каждой; N и RMS индивидуальных ошибок с калибровочной точкой и без неё |
| `pairs/*/metrics.json` | Параметры случая, физика, единицы, фактические настройки сегментов, nfev, причины статусов |
| `pairs/*/trajectory_{A,B}.csv` | Нормированное и калиброванное время, W и диагностика RHS; точка включения одна, RHS на ней справа |
| `convergence.csv` | Контроль W₀=0.1247 м: base, max_step=1e-3/1e-4/1e-5 и joint_fine для всех шести сочетаний, 60 попыток |
| `convergence_checks.json`, `convergence_details.json` | Изменение времени события и W при включении; настройки и статусы каждого сегмента |
| `control_trajectories.png`, `group_errors.png` | Шесть контрольных пар с отметкой включения; две метрики ошибок |
| `free_rhs.csv`, `free_trajectory.csv` | Свободная ветвь, горизонт s=0.02 |
| `metadata.json`, `summary.json`, `report.md` | SHA кода/данных, версии зависимостей, калибровка, полнота и ограничения |

Отсутствующие значения — null/пустая ячейка; RMS не заменяет их нулями. При отказе
расчёт остаётся в серии, в сводке уменьшается число завершённых, команда возвращает 1.
При достижении порога до/на включении сохраняется `event_before_on`: время от начала
доступно, время после включения и отношение после включения недоступны. Горизонт не
считается временем подавления. Точка на пороге в пределах машинного округления
распознаётся на стыке отдельно; это не допуск rtol и не обрезка траектории.

Численная приёмка: 120/120 событий, base/fine изменения W при включении и времени
события ≤1e-4, все расчёты сходимости завершены. Тесты отдельно сравнивают 120
нормированных времён с независимым контрольным CSV в допуске 1e-5. Полный журнал
проверок 1А/1Б/1В включён в CI-артефакт `acceptance-1c-<SHA>` (90 дней).

Научное согласие не является критерием возврата 0: ошибка t_post для задержки 2 с
достигает примерно 15% RMS и сохраняется в отчёте. Значения публикации не сдвигаются.
Альтернативные физические конвенции и чувствительность к порогу остаются в артефакте
1Б; в 1В они не получают новых шкал времени без отдельного согласования физика.

## Этап 2А: пошаговая среда

| Модуль | Ответственность |
|---|---|
| `environment/contracts.py` | State, Observation, TimeScale, команды, StepResult и протоколы |
| `environment/core.py` | Reset/step, расписание, адаптация времени, журнал принятых сегментов |
| `physics/composite.py` | Чистые заменяемые вклады и проверка совместимости общего контекста |
| `environment/config.py` | Закрытый YAML-реестр, определения моделей и синтетическая аналитика |
| `environment/experiment.py` | Экспорт и график; физические модели не импортируют этот модуль |
| `environment/verification.py` | Регрессионные серии против зафиксированной базы |
| `scripts/acceptance_2a.py` | Полная приёмка чистой ревизии, включая прежние команды |

```python
from gardenia.environment.config import load_environment_config
from gardenia.environment.core import Environment
from gardenia.environment.contracts import LegacyECCDAction

config = load_environment_config('configs/c02_2a_legacy.yaml')
env = Environment(config.definition, config.episode)
observation = env.reset()
result = env.step(LegacyECCDAction(enabled=True, offset_m=0.0))
# result.observation — данные для будущего регулятора.
# env.state / env.trajectory / env.segments — инженерные данные.
```

`step` до reset или после завершения запрещён. Некорректные команды и dt отклоняются
до изменения состояния и журнала. Интервал удержания команды заканчивается на первом
из событий: граница шага, нисходящий порог, горизонт, отказ. Граница обычного шага —
`running`; порог — `terminated`; горизонт и отказ — `truncated`. Отказ не выдаётся за успех.
При исключении RHS доступна лишь начальная точка текущего сегмента; частичная траектория,
если её вернул RK45, сохраняется. Нельзя продолжать шаги после завершения без reset.

Расписание разделяет интервалы точно в моменты команд, сохраняя регулярную сетку
управления от t=0. Команда на терминальной границе уже не исполняется. Точка стыка
экспортируется один раз и получает правую команду только после фактического старта
нового шага. Наблюдение не содержит истинное состояние отдельным скрытым полем или reward.

Python API принимает `ModelDefinition(factory, validate_action, description, continuation,
diagnostics)`. Описание обязательно содержит id/version/source/parameters/code_source/units/domain;
для пользовательского кода использовать `source: python_api`. Диагностика — явно переданный
необязательный callback, а не автоматически найденный метод. Пользовательская фабрика не
восстанавливается из YAML. На reset создаются свежие модель и адаптеры; физические компоненты
должны быть чистыми. `continuation=True` включает существующий численный адаптер F(W_stop)
только для пробных состояний решателя. Для синтетических моделей он по умолчанию выключен.

Совместимость вклада определяется `TermRequirements`: единицы м⁻¹, конвенции полной ширины,
нормировки тока/ECCD и обязательные положительные поля общего `EquilibriumContext`. Одной
строки версии недостаточно. `ConstantTestTerm` является только искусственным тестовым вкладом.
Состав компонентов и их параметры сохраняются в описании модели.

К `SolveResult` добавлено необязательное поле `dense` (по умолчанию None), существующие поля
и прежние CSV/JSON сохранены. Оно предоставляет уже вычисленное плотное решение SciPy;
новый интегратор не введён. `Environment.sample` использует его только внутри известной
траектории и предназначен для инженерных проверок. Внешнее время переводится по
s_global=t_start/τ+s_local; производная rhs_norm не делится на τ повторно.

Для строгой проверки W возле порога использовать настройки нового legacy YAML:
rtol=1e-12, atol=1e-14 м, max_step_norm=1e-5. Более грубые настройки цикла 1 проходят
проверку времён, но не все проверки W при смене разбиения. Полная диагностика и границы
приёмки: [результаты 2А](GDN-C02-2A-RESULTS.md).
