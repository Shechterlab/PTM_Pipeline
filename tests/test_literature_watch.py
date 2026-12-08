"""Tests of the literature watch (scripts/74_literature_watch.py) without the network: recorded E-utilities and PubTator3
responses (tests/fixtures/literature_watch) for three papers, a small reference and a small release.

Run from the repository root: python -m pytest -q tests
"""
import argparse
import csv
import datetime as dt
import importlib.util
import json
import shutil
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / 'tests' / 'fixtures' / 'literature_watch'


def load(name):
    spec = importlib.util.spec_from_file_location('literature_watch', ROOT / 'scripts' / name)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


lw = load('74_literature_watch.py')

ENTRIES = [('Q00059', 'TFAM'), ('Q92922', 'SMARCC1'), ('O14744', 'PRMT5'), ('Q86X55', 'CARM1'), ('P84243', 'H3-3A; H3-3B'),
           ('Q15910', 'EZH2'), ('P46100', 'ATRX'), ('P24928', 'POLR2A')]
ENTREZ = [('TFAM', '7019'), ('SMARCC1', '6599'), ('PRMT5', '10419'), ('CARM1', '10498'), ('H3-3A', '3020'), ('H3-3B', '3021'),
          ('EZH2', '2146'), ('ATRX', '546'), ('POLR2A', '5430')]


def write(path: Path, rows: list[list[str]]):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(''.join('\t'.join(r) + '\n' for r in rows), encoding='utf-8')


@pytest.fixture
def repo(tmp_path):
    cfg = json.loads((ROOT / 'config' / 'literature_watch.json').read_text(encoding='utf-8'))
    (tmp_path / 'config').mkdir()
    (tmp_path / 'config' / 'literature_watch.json').write_text(json.dumps(cfg), encoding='utf-8')
    write(tmp_path / cfg['reference']['entries'], [['Entry', 'Entry Name', 'Gene Names (primary)', 'Protein names', 'Length']]
          + [[a, '', g, '', ''] for a, g in ENTRIES])
    write(tmp_path / cfg['reference']['symbol_entrez'], [['symbol', 'entrez_id', 'entrez_symbol']] + [[s, e, 'true'] for s, e in ENTREZ])
    for version in ('v1.0.0', 'v1.10.0'):
        rel = tmp_path / 'releases' / version
        # the older release lacks R1064, so a match on it shows the newest release (by version number) was read
        write(rel / f'human_methylarginine_sites_{version}.tsv', [['site_id', 'uniprot_accession', 'position', 'residue'],
              ['Q00059:R82', 'Q00059', '82', 'R'], ['Q86X55:R551', 'Q86X55', '551', 'R']]
              + ([['Q92922:R1064', 'Q92922', '1064', 'R']] if version == 'v1.10.0' else []))
        write(rel / f'human_methyllysine_sites_{version}.tsv', [['canonical_UniProtAC', 'position', 'residue', 'mark'],
              ['P84243', '28', 'K', 'methyllysine'], ['P24928', '1268', 'K', 'methyllysine']])
    (tmp_path / 'inputs' / 'curation').mkdir(parents=True)
    shutil.copy(ROOT / 'inputs' / 'curation' / 'functional_experiments.tsv', tmp_path / 'inputs' / 'curation' / 'functional_experiments.tsv')
    with open(tmp_path / 'inputs' / 'curation' / 'functional_experiments.tsv', 'a', encoding='utf-8') as fh:
        fh.write('\t'.join(['FE9999', 'Q92922', 'SMARCC1', '1064'] + [''] * 13 + ['42239058'] + [''] * 3) + '\n')
    return tmp_path


def fetch(url, params, post=False):
    if url.endswith('esearch.fcgi'):
        assert params['tool'] == 'ptm_pipeline_literature_watch' and params['usehistory'] == 'y' and post
        return (FIXTURES / 'esearch.json').read_bytes()
    if url.endswith('esummary.fcgi'):
        return (FIXTURES / 'esummary.json').read_bytes()
    assert 'pubtator3-api' in url and params['full'] == 'true'
    return (FIXTURES / 'pubtator.json').read_bytes()


def args(**kw):
    a = dict(backfill=False, since=None, days=8, mark=None, config='config/literature_watch.json', summary='')
    a.update(kw)
    return argparse.Namespace(**a)


def read(path):
    with open(path, encoding='utf-8', newline='') as fh:
        return {r['pmid']: r for r in csv.DictReader(fh, delimiter='\t')}


def test_parsers():
    assert lw.mutation_of({'identifier': 'tmVar:p|SUB|R|82|K;HGVS:p.R82K'}) == ('R', 82, 'K')
    assert lw.mutation_of({'identifier': 'tmVar:p|Allele|R|82'}) is None
    assert lw.mutation_of({'hgvs': 'p.K27M'}) == ('K', 27, 'M')
    assert lw.query_of(['a[tiab]', 'b[tiab] AND c[tiab]']) == '(a[tiab]) OR (b[tiab] AND c[tiab])'
    hits = [m.group(0) for m in lw.HISTONE_NOTATION.finditer('H3K27M and H3.3K27M, H4R3A but not H3K27me3 or H3K4')]
    assert hits == ['H3K27M', 'H3.3K27M', 'H4R3A']


def test_backfill_tiers_and_files(repo):
    report = lw.run(args(backfill=True), fetch, root=repo, today=dt.date(2026, 12, 8))
    arg = read(repo / 'inputs/curation/literature_candidates_methylarginine.tsv')
    assert report['marks']['methylarginine']['release_table'] == 'releases/v1.10.0/human_methylarginine_sites_v1.10.0.tsv'
    assert list(arg) == ['42239058', '41730877', '33130928']  # site tier first, newest first within it
    tfam = arg['41730877']
    assert tfam['tier'] == 'site' and tfam['sites_matched'] == 'TFAM:R82 (R82K)' and tfam['pmc_full_text'] == 'yes'
    assert tfam['mutations_seen'] == 'R82K' and tfam['doi'] == '10.1038/s41467-026-69676-7'
    assert tfam['genes_in_release'] == 'TFAM' and tfam['already_curated'] == 'no' and tfam['first_seen'] == '2026-12-08'
    baf = arg['42239058']
    assert baf['tier'] == 'site' and baf['sites_matched'].startswith('SMARCC1:R1064') and baf['already_curated'] == 'yes'
    assert baf['pmc_full_text'] == 'no' and baf['adma_flag'] == 'no'
    assert arg['33130928']['tier'] == 'other'
    lys = read(repo / 'inputs/curation/literature_candidates_methyllysine.tsv')
    h3 = lys['33130928']
    assert h3['tier'] == 'site' and h3['sites_matched'] == 'H3-3A:K28 (H3K27M)' and h3['histone_flag'] == 'yes'
    assert h3['site_offset'] == 'H3-3A:K27 in the paper is K28 in UniProt' and h3['already_curated'] == ''
    seen = read(repo / 'inputs/curation/literature_seen_methyllysine.tsv')
    assert set(seen) == {'41730877', '42239058', '33130928'} and all(r['in_pubtator'] == 'yes' for r in seen.values())
    assert report['marks']['methylarginine']['proteins_with_site_paper'] == 2
    md = lw.summary_markdown(report)
    assert '[41730877](https://pubmed.ncbi.nlm.nih.gov/41730877/)' in md and '## methyllysine' in md


def test_weekly_run_keeps_decision_and_first_seen(repo):
    lw.run(args(backfill=True), fetch, root=repo, today=dt.date(2026, 12, 1))
    path = repo / 'inputs/curation/literature_candidates_methylarginine.tsv'
    text = path.read_text(encoding='utf-8').splitlines()
    head = text[0].split('\t')
    rows = [ln.split('\t') for ln in text[1:]]
    for r in rows:
        if r[0] == '41730877':
            r[head.index('decision')] = 'reviewed'
    path.write_text('\n'.join(['\t'.join(head)] + ['\t'.join(r) for r in rows]) + '\n', encoding='utf-8')
    report = lw.run(args(days=8), fetch, root=repo, today=dt.date(2026, 12, 8))
    assert report['marks']['methylarginine']['new'] == 0 and report['marks']['methylarginine']['annotated'] == 0
    after = read(path)
    assert after['41730877']['decision'] == 'reviewed' and after['41730877']['first_seen'] == '2026-12-01'
    assert list(after['41730877']) == lw.COLUMNS


def test_paper_missing_from_pubtator_is_retried(repo):
    def no_pubtator(url, params, post=False):
        return b'{"PubTator3": []}' if 'pubtator3-api' in url else fetch(url, params, post)
    lw.run(args(backfill=True, mark=['methylarginine']), no_pubtator, root=repo, today=dt.date(2026, 12, 1))
    seen = read(repo / 'inputs/curation/literature_seen_methylarginine.tsv')
    assert all(r['in_pubtator'] == 'no' for r in seen.values())
    report = lw.run(args(days=8, mark=['methylarginine']), fetch, root=repo, today=dt.date(2026, 12, 8))
    assert report['marks']['methylarginine']['annotated'] == 3 and report['marks']['methylarginine']['new'] == 0
    cand = read(repo / 'inputs/curation/literature_candidates_methylarginine.tsv')
    assert cand['41730877']['tier'] == 'site' and cand['41730877']['first_seen'] == '2026-12-01'


def test_config_queries_cover_the_terms():
    cfg = json.loads((ROOT / 'config' / 'literature_watch.json').read_text(encoding='utf-8'))
    arg = lw.query_of(cfg['marks']['methylarginine']['query'])
    for term in ('"arginine methylation"', 'methylarginine', '"asymmetric dimethylarginine"', '"symmetric dimethylarginine"',
                 '"omega-N-methylarginine"', '"Protein-Arginine N-Methyltransferases"[MeSH]', 'PRMT9', 'CARM1', 'TDRD3',
                 'SMN1', 'SMNDC1', '"Tudor domain"'):
        assert term in arg, term
    lys = lw.query_of(cfg['marks']['methyllysine']['query'])
    for term in ('"lysine methylation"', 'trimethyllysine', '"Histone-Lysine N-Methyltransferase"[MeSH]', 'CAMKMT', 'KDM8',
                 'LSD1', 'PWWP', '"MBT domain"', '"PHD finger"', 'chromodomain'):
        assert term in lys, term


def test_refused_pubtator_batch_is_split():
    import urllib.error

    def refusing(url, params, post=False):
        if '42239058' in params['pmids'].split(','):
            raise urllib.error.HTTPError(url, 400, 'Bad Request', None, None)
        docs = json.loads((FIXTURES / 'pubtator.json').read_text(encoding='utf-8'))['PubTator3']
        return json.dumps({'PubTator3': [d for d in docs if str(d['pmid']) in params['pmids'].split(',')]}).encode()
    got = lw.pubtator(refusing, ['41730877', '42239058', '33130928'])
    assert set(got) == {'41730877', '33130928'} and got['41730877']['full_text']
