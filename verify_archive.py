"""Verify distributed SHA-256 hashes without third-party packages."""
import hashlib
from pathlib import Path


def main():
    root = Path(__file__).resolve().parent
    count = 0
    for line in (root / 'SHA256SUMS.txt').read_text(encoding='utf-8').splitlines():
        expected, name = line.split('  ', 1)
        path = (root / name).resolve()
        if not path.is_relative_to(root):
            raise ValueError(f'Invalid manifest path: {name}')
        h = hashlib.sha256()
        with path.open('rb') as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b''):
                h.update(block)
        if h.hexdigest() != expected:
            raise ValueError(f'Checksum mismatch: {name}')
        count += 1
    print(f'PASS: {count} distributed files match SHA256SUMS.txt')


if __name__ == '__main__':
    main()
