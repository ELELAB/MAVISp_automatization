#!/usr/bin/env python3
"""Build MAVISp input from proteins, MANE summary and find_match.py results."""
import argparse
import json
import re
from pathlib import Path

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

COLUMNS = [
    'protein', 'uniprot_ac', 'uniprot_id', 'trimmed', 'ref_seq', 'enst_id',
    'research_field', 'binding_state', 'input_pdb', 'structure_source', 'model',
    'curator_name', 'affiliation', 'linker_design'
]
REVIEW_COLUMNS = [
    'protein', 'uniprot_ac', 'ref_seq', 'enst_id', 'refseq_selection_status',
    'perfect_match_candidates', 'mane_candidates', 'uniprot_id',
    'sequence_length', 'pdb_status', 'issues'
]


def clean(value):
    return '' if pd.isna(value) else str(value).strip()


def accession_base(value):
    return re.sub(r'\.\d+$', '', clean(value))


def read_table(path, separator):
    table = pd.read_csv(path, sep=separator, dtype=str, encoding='utf-8-sig',
                        keep_default_na=False, low_memory=False)
    table.columns = table.columns.str.strip()
    return table


def require_columns(table, columns, path):
    missing = sorted(set(columns) - set(table.columns))
    if missing:
        raise ValueError(f'{path}: missing columns: {missing}')


def load_proteins(path):
    df = read_table(path, ',')
    require_columns(df, ('PROTEIN', 'UNIPROT'), path)
    df['PROTEIN'] = df['PROTEIN'].map(clean)
    df['UNIPROT'] = df['UNIPROT'].map(clean)
    df = df[(df['PROTEIN'] != '') & (df['UNIPROT'] != '')]
    df = df.drop_duplicates(subset=['PROTEIN', 'UNIPROT'])
    conflict = df.groupby('PROTEIN')['UNIPROT'].nunique()
    if (conflict > 1).any():
        raise ValueError('Conflicting UniProt accessions for: ' +
                         ', '.join(conflict[conflict > 1].index))
    return df


def load_mane(path):
    # MANE summary distributed as tab-separated text (sometimes prefixed by #).
    df = pd.read_csv(path, sep='\t', dtype=str, encoding='utf-8-sig',
                     keep_default_na=False, comment='#')
    df.columns = df.columns.str.strip()
    require_columns(df, ('symbol', 'RefSeq_prot', 'MANE_status'), path)
    for col in ('symbol', 'MANE_status'):
        df[col] = df[col].map(clean)
    df['RefSeq_prot'] = df['RefSeq_prot'].map(accession_base)
    return df


def load_matches(path):
    df = read_table(path, ',')
    require_columns(df, ('UniProt_AC', 'RefSeq_ID', 'Sequence_Identity(%)',
                         'UniProt_seq_length', 'RefSeq_seq_length'), path)
    df['UniProt_AC'] = df['UniProt_AC'].map(clean)
    df['RefSeq_ID'] = df['RefSeq_ID'].map(accession_base)
    for col in ('Sequence_Identity(%)', 'UniProt_seq_length', 'RefSeq_seq_length'):
        df[col] = pd.to_numeric(df[col], errors='coerce')
    return df


def select_refseq(protein, accession, matches, mane):
    rows = matches[matches['UniProt_AC'] == accession]
    if rows.empty:
        return '', 'no_sequence_comparison', [], []
    perfect = rows[
        (rows['Sequence_Identity(%)'] == 100.0) &
        (rows['UniProt_seq_length'] == rows['RefSeq_seq_length']) &
        (rows['RefSeq_seq_length'] > 0)
    ]
    candidates = sorted(set(
        value for value in perfect['RefSeq_ID']
        if re.fullmatch(r'NP_\d+', value)
    ))
    if not candidates:
        return '', 'no_100_percent_match', [], []
    if len(candidates) == 1:
        return candidates[0], 'unique_100_percent_match', candidates, []
    mane_rows = mane[
        (mane['symbol'] == protein) &
        (mane['MANE_status'].str.contains('MANE Select', case=False, regex=False))
    ]
    mane_ids = set(mane_rows['RefSeq_prot'])
    selected = sorted(set(candidates) & mane_ids)
    if len(selected) == 1:
        return selected[0], 'mane_selected_among_100_percent', candidates, selected
    return '', 'ambiguous_100_percent_matches', candidates, selected


def select_ensembl_transcript(refseq_id, mane):
    if not refseq_id or 'Ensembl_nuc' not in mane.columns:
        return ''
    rows = mane.loc[mane['RefSeq_prot'] == refseq_id, 'Ensembl_nuc']
    candidates = {accession_base(value) for value in rows}
    transcripts = {value for value in candidates if re.fullmatch(r'ENST\d+', value)}
    return next(iter(transcripts)) if len(transcripts) == 1 else ''


def make_session():
    session = requests.Session()
    retry = Retry(total=4, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504])
    session.mount('https://', HTTPAdapter(max_retries=retry))
    session.headers['User-Agent'] = 'MAVISp-input-preparation/3.0'
    return session


def get_uniprot(accession, session, cache_dir):
    cache_path = cache_dir / f'{accession}.json'
    if cache_path.exists():
        data = json.loads(cache_path.read_text())
    else:
        response = session.get(
            f'https://rest.uniprot.org/uniprotkb/{accession}.json', timeout=45)
        response.raise_for_status()
        data = response.json()
        temp = cache_path.with_suffix('.json.tmp')
        temp.write_text(json.dumps(data))
        temp.replace(cache_path)
    entry = clean(data.get('uniProtkbId'))
    length = data.get('sequence', {}).get('length')
    if not entry or not isinstance(length, int) or length < 2:
        raise ValueError(f'Incomplete UniProt entry for {accession}')
    return entry, length


def valid_pdb(path):
    if not path.is_file() or path.stat().st_size == 0:
        return False
    with path.open('r', errors='replace') as handle:
        return any(line.startswith('ATOM  ') for line in handle)


def download_pdb(accession, model_version, pdb_dir, session):
    target = pdb_dir / f'{accession}.pdb'
    if valid_pdb(target):
        return 'already_exists'
    url = f'https://alphafold.ebi.ac.uk/files/AF-{accession}-F1-model_{model_version}.pdb'
    response = session.get(url, timeout=120)
    if response.status_code == 404:
        return 'no_afdb_model'
    response.raise_for_status()
    temp = target.with_suffix('.pdb.tmp')
    try:
        temp.write_bytes(response.content)
        if not valid_pdb(temp):
            raise ValueError('Downloaded response does not contain PDB ATOM records')
        temp.replace(target)
    finally:
        if temp.exists():
            temp.unlink()
    return 'downloaded'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--proteins', required=True, help='PROTEIN,UNIPROT CSV')
    parser.add_argument('--matches', required=True, help='CSV output of find_match.py')
    parser.add_argument('--refseq', required=True, help='MANE summary TSV')
    parser.add_argument('--output', default='mavisp_input.csv')
    parser.add_argument('--report', default='mavisp_input_review.csv')
    parser.add_argument('--pdb-dir', default='.')
    parser.add_argument('--cache', default='uniprot_cache')
    parser.add_argument('--af-version', default='v6')
    parser.add_argument('--research-field', default='elegant')
    parser.add_argument('--structure-source', default='AFDB')
    parser.add_argument('--model', default='v6')
    parser.add_argument('--curator', default='Elena Papaleo')
    parser.add_argument('--affiliation', default='DCI, Denmark; DTU, Denmark')
    args = parser.parse_args()

    proteins = load_proteins(args.proteins)
    matches = load_matches(args.matches)
    mane = load_mane(args.refseq)
    pdb_dir = Path(args.pdb_dir)
    cache_dir = Path(args.cache)
    pdb_dir.mkdir(parents=True, exist_ok=True)
    cache_dir.mkdir(parents=True, exist_ok=True)
    session = make_session()
    prepared, review = [], []

    for index, row in enumerate(proteins.itertuples(index=False), 1):
        protein, accession = row.PROTEIN, row.UNIPROT
        refseq_id, selection, candidates, mane_candidates = select_refseq(
            protein, accession, matches, mane)
        enst_id = select_ensembl_transcript(refseq_id, mane)
        problems = []
        if not refseq_id:
            problems.append(selection)
        uniprot_id, length, trimmed = '', '', ''
        try:
            uniprot_id, length = get_uniprot(accession, session, cache_dir)
            trimmed = f'2-{length}'
        except (requests.RequestException, ValueError, OSError, json.JSONDecodeError) as e:
            problems.append('uniprot_lookup_failed')
            print(f'  UniProt lookup error for {accession}: {e}')
        try:
            pdb_status = download_pdb(accession, args.af_version, pdb_dir, session)
        except (requests.RequestException, OSError, ValueError) as e:
            pdb_status = 'download_error'
            print(f'  PDB download error for {accession}: {e}')
        if pdb_status not in ('downloaded', 'already_exists'):
            problems.append(pdb_status)
        prepared.append({
            'protein': protein, 'uniprot_ac': accession,
            'uniprot_id': uniprot_id, 'trimmed': trimmed, 'ref_seq': refseq_id,
            'enst_id': enst_id,
            'research_field': args.research_field,
            'binding_state': 'free',
            'input_pdb': f'{accession}.pdb',
            'structure_source': args.structure_source,
            'model': args.model, 'curator_name': args.curator,
            'affiliation': args.affiliation, 'linker_design': 'false'
        })
        review.append({
            'protein': protein, 'uniprot_ac': accession,
            'ref_seq': refseq_id, 'enst_id': enst_id, 'refseq_selection_status': selection,
            'perfect_match_candidates': ';'.join(candidates),
            'mane_candidates': ';'.join(mane_candidates),
            'uniprot_id': uniprot_id, 'sequence_length': length,
            'pdb_status': pdb_status, 'issues': ';'.join(problems)
        })
        print(f'[{index}/{len(proteins)}] {protein} ({accession}) '
              f'RefSeq={refseq_id or "EMPTY"} [{selection}] PDB={pdb_status}')

    pd.DataFrame(prepared, columns=COLUMNS).to_csv(args.output, index=False)
    pd.DataFrame(review, columns=REVIEW_COLUMNS).to_csv(args.report, index=False)
    print(f'\nSaved {len(prepared)} proteins to {args.output}')
    print(f'Saved full audit ({sum(bool(r["issues"]) for r in review)} with issues) to {args.report}')
    print('IMPORTANT: 100.00% identity from rounded results is not proof of exact identity. '
          'Confirm against original sequences for critical entries.')


if __name__ == '__main__':
    main()
