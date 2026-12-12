"""Command-line entry point for Cycle 1 numerical experiments."""

import argparse
from pathlib import Path
import sys

from gardenia.config import load_config
from gardenia.experiment import run_convergence, run_experiment


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Gardenia: численные эксперименты цикла 1")
    parser.add_argument("command", choices=("run", "convergence", "mre-study", "mre-extended", "env-run"))
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, help="Новый каталог результатов")
    args = parser.parse_args(argv)
    try:
        if args.command == "env-run":
            from gardenia.environment.config import load_environment_config
            from gardenia.environment.experiment import run_environment
            success = run_environment(load_environment_config(args.config), args.out)
            print(f"Результаты: {args.out}")
            return 0 if success else 1
        config = load_config(args.config)
        if config.kind == "mre":
            from gardenia.mre_experiment import save_pair, study
            if args.command == "mre-extended":
                from gardenia.mre_extended import study as extended_study
                success = extended_study(config, args.out)
            elif args.command == "mre-study":
                success = study(config, args.out)
            elif args.command == "run":
                metrics = save_pair(config, args.out)
                success = all(r['status'] != 'solver_failed' for r in metrics['scenarios'].values())
            else:
                raise ValueError('Use mre-study for Stage 1B convergence and the primary series')
        elif args.command in ("mre-study", "mre-extended"):
            raise ValueError(f'{args.command} requires kind: mre')
        elif args.command == "convergence":
            success = run_convergence(config, args.out)
        else:
            metrics = run_experiment(config, args.out)
            success = all(item["status"] != "solver_failed" for item in metrics["scenarios"].values())
            for name, result in metrics["scenarios"].items():
                print(f"{name}: {result['status']}, stop_s={result['stop_s']}")
                if result["status"] == "solver_failed":
                    print(result["message"], file=sys.stderr)
            print(f"R={metrics['ratio_A_over_B']}")
        print(f"Результаты: {args.out}")
        return 0 if success else 1
    except (ValueError, OSError) as error:
        print(f"Ошибка: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
