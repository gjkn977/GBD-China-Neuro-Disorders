"""Verify builder provenance and input hashes before running the R models."""
import argparse
import hashlib
import json
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs', type=Path, default=Path('data/derived'))
    args = p.parse_args()
    metadata = json.loads((args.inputs / 'input_manifest.json').read_text(encoding='utf-8'))
    required = {'model_inputs_bapc_method3.csv', 'model_inputs_scenario_ADOD_metabolic.csv', 'age_stand.csv'}
    if not required.issubset(metadata['output_sha256']):
        raise ValueError('Required current-input hashes are absent')
    for name, expected in metadata['output_sha256'].items():
        path = args.inputs / name
        if path.parent.resolve() != args.inputs.resolve():
            raise ValueError('Manifest contains a path outside the input directory')
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError('Input hash mismatch: ' + name)
    if metadata['method'] != 'GBD2023 anchor x WPP2024 age-sex relative trajectory':
        raise ValueError('Not a current Method 3 build')
    print('PASS: current-input provenance and ' + str(len(metadata['output_sha256'])) + ' file hashes')


if __name__ == '__main__':
    main()
