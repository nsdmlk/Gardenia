"""Reproduce Stage 2A acceptance from a clean checkout, including Cycle 1 CLI."""
import argparse
from importlib.metadata import version
import json
from pathlib import Path
import platform
import subprocess
import sys
import xml.etree.ElementTree as ET

from gardenia.experiment import metadata,write_json
from gardenia.environment.config import load_environment_config
from gardenia.environment.experiment import run_environment
from gardenia.environment.verification import reference_series,partition_series,verify_baseline

ROOT=Path(__file__).resolve().parents[1]


def require(ok,message):
    if not ok:raise ValueError(message)


def main(args):
    info=metadata()
    require(info['git_commit'] is not None and info['git_dirty'] is False,'Acceptance requires a clean checkout')
    require(platform.python_version_tuple()[:2]==('3','12'),'Python 3.12 required')
    for line in (ROOT/'requirements-lock.txt').read_text().splitlines():
        if '==' in line and not line.lstrip().startswith('#'):
            package,pinned=line.split('==',1)
            require(version(package.strip())==pinned.strip(),f'Lock mismatch: {package}')
    verify_baseline(ROOT)
    out=args.out.resolve();out.mkdir(parents=True,exist_ok=False)
    args.created_output=out
    write_json(out/'metadata.json',info)
    with (out/'pytest.log').open('w') as log:
        completed=subprocess.run([sys.executable,'-m','pytest','-q',f'--junitxml={out/"pytest.xml"}'],
                                 cwd=ROOT,stdout=log,stderr=subprocess.STDOUT)
    tree=ET.parse(out/'pytest.xml')
    cases=tree.findall('.//testcase')
    require(completed.returncode==0 and not tree.findall('.//failure') and not tree.findall('.//error')
            and not tree.findall('.//skipped'),'Tests failed or skipped; see pytest.log')
    covered=set()
    for case in cases:
        name=case.attrib['name']
        if 'a2_' in name:
            for token in name.split('a2_',1)[1].split('_'):
                if token.isdigit():covered.add(int(token))
                else:break
    require(covered==set(range(1,18)),f'Missing A2 test groups: {set(range(1,18))-covered}')
    # Execute old public commands, rather than inferring compatibility from imports.
    old_runs=[('run','synthetic_pair.yaml','linear'),('run','synthetic_exponential.yaml','exponential'),
              ('convergence','synthetic_pair.yaml','convergence_linear'),
              ('convergence','synthetic_exponential.yaml','convergence_exponential'),
              ('mre-study','mre_pair.yaml','1b'),('mre-extended','mre_pair.yaml','1c')]
    with (out/'legacy-cli.log').open('w') as log:
        for command,config,label in old_runs:
            target=out/'legacy'/label
            subprocess.run([sys.executable,'-m','gardenia.cli',command,'--config',str(ROOT/'configs'/config),
                            '--out',str(target)],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,check=True)
            saved=json.loads((target/'metadata.json').read_text())
            require(saved['git_commit']==info['git_commit'] and saved['git_dirty'] is False,'Legacy provenance mismatch')
            require(saved['run_status']=='complete','Legacy run incomplete')
    for label in ('synthetic','legacy'):
        require(run_environment(load_environment_config(ROOT/f'configs/c02_2a_{label}.yaml'),out/'examples'/label),'Example failed')
    regression=reference_series(ROOT,out/'regression')
    partition=partition_series(ROOT,out/'partition')
    ok=regression['passed'] and partition['passed'] and partition['base_time_passed']
    summary={'numerical_acceptance':ok,'tests':len(cases),'groups':sorted(covered),
             'regression':regression,'partition':partition,
             'trajectory_precision_policy':'Base settings retained as diagnostics; certified legacy environment uses rtol=1e-12, atol_m=1e-14, max_step_norm=1e-5',
             'scientific_acceptance':'Not implied; physical review remains separate'}
    write_json(out/'summary.json',summary)
    info.update(run_status='complete' if ok else 'solver_failed',numerical_acceptance=ok)
    write_json(out/'metadata.json',info)
    rows='\n'.join(f'| A2-{n:02d} | ' + ('пройдена на fine; ограничение base описано ниже' if n==14 else 'проверка пройдена') + ' |' for n in sorted(covered))
    (out/'report.md').write_text(f'''# Приёмка 2А

Ревизия `{info['git_commit']}`, чистое дерево. Python {info['python']}.
{len(cases)} тестов; старые команды 1А–1В выполнены отдельно.

| Критерий | Результат |
|---|---|
{rows}

120 сценариев: {regression['completed']}/120 событий, максимальная относительная ошибка времени
{regression['max_time_relative_error']}. RMS отношений основной серии: {regression['primary_rms_ratio_pct']}%.

A2-14: исходные допуски 1Б/1В проходят сравнение времён, но {partition['base_width_failures']}
базовых сравнений не проходят строгую проверку W на общей сетке до порога.
При fine-проверке с одинаковыми уточнёнными допусками исходной MRE и новой среды (rtol=1e-12,
atol=1e-14 м, max_step=1e-5) все сравнения проходят; максимальная ошибка W / допуск =
{partition['fine_max_width_error_over_tolerance']}. Допуск W не ослаблен; физика не изменена.
Эти настройки явно записаны в новом legacy-конфиге. Базовые неуспешные сравнения сохранены
в `partition/partition.csv`; их нельзя трактовать как прошедшие проверки траекторий.

Калиброванная шкала и физические ограничения цикла 1 сохраняются. Научная приёмка отдельно.
''',encoding='utf-8')
    require(ok,'Numerical acceptance failed')
    print(json.dumps({'out':str(out),'tests':len(cases),'accepted':ok,'sha':info['git_commit']},ensure_ascii=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    try:main(args)
    except (ValueError,OSError,subprocess.CalledProcessError) as error:
        if hasattr(args,'created_output'):
            info=metadata()
            info.update(run_status='solver_failed',message=str(error))
            write_json(args.created_output/'metadata.json',info)
        print(f'Acceptance failed: {error}',file=sys.stderr)
        raise SystemExit(1)
