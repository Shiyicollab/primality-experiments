"""Create a separate, empty timing workspace without overwriting archived data."""
import argparse
from pathlib import Path
import shutil

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--regenerate-inputs', action='store_true',
                        help='Copy parameter certificates but omit all input files.')
    args = parser.parse_args()
    target = args.output.resolve()
    if target.exists():
        parser.error('Output must not already exist; use a new directory.')
    target.mkdir(parents=True)
    for path in ROOT.glob('*.py'):
        shutil.copy2(path, target / path.name)
    for name in ('requirements.txt', 'README.md', 'README_zh.md'):
        shutil.copy2(ROOT / name, target / name)
    data = target / 'data'
    data.mkdir()
    for name in ('design.json', 'parameter_certificates.json'):
        shutil.copy2(ROOT / 'data' / name, data / name)
    if not args.regenerate_inputs:
        for suite in ('small', 'scale', 'large'):
            name = f'{suite}_inputs.jsonl'
            shutil.copy2(ROOT / 'data' / name, data / name)
    print(f'Prepared {target}; no timings or historical environment metadata copied.')
    print('Run commands from this new directory; see README.md.')


if __name__ == '__main__':
    main()
