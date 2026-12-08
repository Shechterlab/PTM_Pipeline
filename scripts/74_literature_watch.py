#!/usr/bin/env python3
"""Find candidate papers on methylarginine and methyllysine for hand curation (inputs/curation/README.md).

    python scripts/74_literature_watch.py [--days 8 | --since YYYY/MM/DD | --backfill] [--mark methylarginine] [--summary FILE]

For each mark of config/literature_watch.json, PubMed is searched with the mark's query (E-utilities esearch with the
history server, then esummary for title, journal, date and DOI): --backfill over all publication dates, --since and --days
over the Entrez date (EDAT), so a weekly run sees what PubMed added that week. The papers new to the mark's seen file (and
those PubTator3 did not hold on an earlier run) are exported from PubTator3 as BioC JSON, with the full text where PMC has
it, and read for their Gene and ProteinMutation annotations. Genes are mapped to the UniProt entries of the newest release's
site table of the mark: an NCBI Gene ID through org.Hs.eg.db's symbols (inputs/disease) and each entry's primary gene
names; a gene of another species through its symbol in upper case. Each paper gets a tier:

  site         a mutation of the mark's residue (R or K) at a site of the release in that gene. A histone is numbered without
               the initiator methionine, as the literature does (H3K27 is UniProt K28): position + 1 counts as the site
               and is noted in site_offset; histone notation such as H3K27M or H4R3A counts as a mutation of that histone
  site_offset  the same, at position - 1 or + 1 of a site of a protein that is not a histone (initiator methionine numbering)
  substrate    a release protein other than the mark's enzymes and readers named in the title or abstract, with methylation
               wording there
  enzyme_only  only the mark's enzymes or readers
  other        none of these

Nothing is written to inputs/curation/functional_experiments.tsv: the candidates are for a person to read. The candidates
file keeps each paper's first_seen date and the curator's decision column across runs. NCBI_EMAIL and NCBI_API_KEY are read
from the environment when set; requests are kept to 3 per second (10 to E-utilities with a key).
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EUTILS = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
PUBTATOR = 'https://www.ncbi.nlm.nih.gov/research/pubtator3-api/publications/export/biocjson'
TOOL = 'ptm_pipeline_literature_watch'
ESEARCH_MAX = 9999            # PubMed's esearch returns at most 10,000 records per query: wider windows are split
ESUMMARY_BATCH = 400
PUBTATOR_BATCH = 100
TIERS = ['site', 'site_offset', 'substrate', 'enzyme_only', 'other']
COLUMNS = ['pmid', 'doi', 'year', 'pub_date', 'journal', 'title', 'tier', 'genes_in_release', 'accessions', 'sites_matched',
           'site_offset', 'mutations_seen', 'pmc_full_text', 'adma_flag', 'histone_flag', 'first_seen', 'already_curated',
           'decision']
SEEN_COLUMNS = ['pmid', 'first_seen', 'last_checked', 'in_pubtator']
SKIP_SECTIONS = {'REF', 'COMP_INT', 'AUTH_CONT', 'ACK_FUND', 'SUPPL'}
HISTONE_NOTATION = re.compile(r'\bH(1|2A|2B|3|4)(?:\.\d+)?[ -]?([RK])(\d{1,3})([ACDEFGHIKLMNPQSTVWY])(?![a-z0-9])')


# ---- HTTP -------------------------------------------------------------------------------------------------------------

class Fetcher:
    """GET (or POST, as E-utilities asks for long lists of IDs) with a per-host pause between requests and retries on
    429, 5xx and network errors."""

    def __init__(self, ncbi_key: bool):
        self.gap = {'eutils.ncbi.nlm.nih.gov': 1 / 10 if ncbi_key else 1 / 3, 'www.ncbi.nlm.nih.gov': 1 / 3}
        self.last: dict[str, float] = {}

    def __call__(self, url: str, params: dict, post: bool = False) -> bytes:
        host = urllib.parse.urlparse(url).netloc
        body = urllib.parse.urlencode(params)
        full, data = (url, body.encode()) if post else (url + '?' + body, None)
        for attempt in range(6):
            wait = self.last.get(host, 0) + self.gap.get(host, 1 / 3) - time.monotonic()
            if wait > 0:
                time.sleep(wait)
            self.last[host] = time.monotonic()
            try:
                with urllib.request.urlopen(urllib.request.Request(full, data=data, headers={'User-Agent': TOOL}), timeout=120) as r:
                    return r.read()
            except urllib.error.HTTPError as e:
                if e.code not in (429, 500, 502, 503, 504) or attempt == 5:
                    raise
            except (urllib.error.URLError, TimeoutError, ConnectionError):
                if attempt == 5:
                    raise
            time.sleep(2 ** attempt)
        raise RuntimeError(full)


def log(msg: str) -> None:
    print(msg, file=sys.stderr, flush=True)


def ncbi_params() -> dict:
    p = {'tool': TOOL}
    for env, key in (('NCBI_EMAIL', 'email'), ('NCBI_API_KEY', 'api_key')):
        if os.environ.get(env):
            p[key] = os.environ[env]
    return p


# ---- PubMed -----------------------------------------------------------------------------------------------------------

def query_of(clauses: list[str]) -> str:
    return ' OR '.join(f'({c})' for c in clauses)


def esearch(fetch, term: str, datetype: str, mindate: str, maxdate: str) -> dict:
    p = dict(ncbi_params(), db='pubmed', term=term, retmode='json', retmax=ESEARCH_MAX, usehistory='y', datetype=datetype,
             mindate=mindate, maxdate=maxdate)
    return json.loads(fetch(EUTILS + 'esearch.fcgi', p, post=True))['esearchresult']


def search(fetch, term: str, datetype: str, start: dt.date, end: dt.date) -> list[str]:
    """PMIDs of the query in the date window, splitting the window while it holds more than esearch returns."""
    r = esearch(fetch, term, datetype, start.strftime('%Y/%m/%d'), end.strftime('%Y/%m/%d'))
    if int(r['count']) <= ESEARCH_MAX or start >= end:
        return list(r['idlist'])
    mid = start + (end - start) / 2
    return search(fetch, term, datetype, start, mid) + search(fetch, term, datetype, mid + dt.timedelta(days=1), end)


def esummary(fetch, pmids: list[str]) -> dict[str, dict]:
    out = {}
    for i in range(0, len(pmids), ESUMMARY_BATCH):
        p = dict(ncbi_params(), db='pubmed', id=','.join(pmids[i:i + ESUMMARY_BATCH]), retmode='json')
        res = json.loads(fetch(EUTILS + 'esummary.fcgi', p, post=True)).get('result', {})
        for uid in res.get('uids', []):
            d = res[uid]
            ids = {a.get('idtype'): a.get('value', '') for a in d.get('articleids', [])}
            date = (d.get('sortpubdate') or '')[:10].replace('/', '-')
            out[uid] = {'pmid': uid, 'doi': ids.get('doi', ''), 'year': date[:4], 'pub_date': date,
                        'journal': d.get('fulljournalname') or d.get('source', ''), 'title': clean(d.get('title', ''))}
    return out


def clean(text: str) -> str:
    return re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', '', text.replace('\t', ' '))).strip()


# ---- PubTator3 --------------------------------------------------------------------------------------------------------

def pubtator(fetch, pmids: list[str]) -> dict[str, dict]:
    """What read_document takes from each paper's BioC JSON, by PMID, with the full text where PubTator3 has it
    (full=true). Each batch is read as it comes, as the full texts of a backfill do not fit in memory together."""
    out = {}
    for i in range(0, len(pmids), PUBTATOR_BATCH):
        if i and not i % (PUBTATOR_BATCH * 50):
            log(f'PubTator3: {i} of {len(pmids)} PMIDs requested')
        for doc in pubtator_batch(fetch, pmids[i:i + PUBTATOR_BATCH]):
            out[str(doc.get('pmid') or doc.get('id'))] = read_document(doc)
    return out


def pubtator_batch(fetch, pmids: list[str]) -> list[dict]:
    """One export request. PubTator3 answers 400 to some batches: the batch is then split, down to single PMIDs, and a
    PMID still refused is left out (its paper counts as not in PubTator3 and is tried again on the next run)."""
    try:
        raw = fetch(PUBTATOR, {'pmids': ','.join(pmids), 'full': 'true'})
    except urllib.error.HTTPError as e:
        if e.code != 400:
            raise
        if len(pmids) == 1:
            log(f'PubTator3 refused PMID {pmids[0]}')
            return []
        half = len(pmids) // 2
        return pubtator_batch(fetch, pmids[:half]) + pubtator_batch(fetch, pmids[half:])
    docs = json.loads(raw) if raw.strip() else {}
    return docs.get('PubTator3', docs if isinstance(docs, list) else [])


def mutation_of(infons: dict) -> tuple[str, int, str] | None:
    """(wild-type residue, position, mutant residue) of a tmVar protein substitution, e.g. p|SUB|R|216|K."""
    m = re.search(r'p\|SUB\|([A-Z])\|(\d+)\|([A-Z*])', infons.get('identifier') or '')
    if not m:
        m = re.fullmatch(r'p\.([A-Z])(\d+)([A-Z*])', infons.get('hgvs') or '')
    return (m.group(1), int(m.group(2)), m.group(3)) if m else None


def ids_of(infons: dict) -> list[str]:
    return [x for x in re.split(r'[;,]', str(infons.get('identifier') or '')) if x.isdigit()]


def read_document(doc: dict) -> dict:
    """Genes of the title and abstract, mutations (with the genes they are attached to) and whether full text came."""
    ta_genes, mutations, ta_text, full = [], [], [], False
    for p in doc.get('passages', []):
        inf = p.get('infons', {})
        section = inf.get('section_type', '')
        if section in SKIP_SECTIONS:
            continue
        in_ta = section in ('TITLE', 'ABSTRACT') or (not section and inf.get('type', '') in ('title', 'abstract'))
        full = full or section not in ('', 'TITLE', 'ABSTRACT')
        if in_ta:
            ta_text.append(p.get('text', ''))
        genes_here = []
        for a in p.get('annotations', []):
            ai = a.get('infons', {})
            if ai.get('type') == 'Gene':
                genes_here.append((tuple(ids_of(ai)), ai.get('name') or a.get('text', '')))
        genes_here = tuple(dict.fromkeys(genes_here))
        if in_ta:
            ta_genes += genes_here
        for a in p.get('annotations', []):
            ai = a.get('infons', {})
            if ai.get('type') == 'Variant' and ai.get('subtype') == 'ProteinMutation':
                mut = mutation_of(ai)
                if mut:
                    gid = tuple(str(g) for g in (ai.get('gene_ids') or ([ai['gene_id']] if ai.get('gene_id') else [])))
                    mutations.append((mut, a.get('text', ''), gid, genes_here, ''))
        for m in HISTONE_NOTATION.finditer(p.get('text', '')):
            mutations.append(((m.group(2), int(m.group(3)), m.group(4)), m.group(0), (), (), 'H' + m.group(1)))
    keys = ('mut', 'text', 'gene_ids', 'genes_here', 'histone')
    return {'ta_genes': list(dict.fromkeys(ta_genes)), 'mutations': [dict(zip(keys, m)) for m in dict.fromkeys(mutations)],
            'full_text': full, 'ta_text': ' '.join(ta_text)}


# ---- Reference and release --------------------------------------------------------------------------------------------

def version_key(name: str) -> tuple:
    return tuple(int(x) for x in re.findall(r'\d+', name))


def newest_table(releases: Path, pattern: str) -> Path:
    for d in sorted((d for d in releases.glob('v*') if d.is_dir()), key=lambda d: version_key(d.name), reverse=True):
        path = d / pattern.format(version=d.name)
        if path.exists():
            return path
    raise SystemExit(f'no release in {releases} has {pattern}')


def read_tsv(path: Path) -> list[dict]:
    with open(path, encoding='utf-8', newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


class Reference:
    """Gene IDs and symbols to reviewed UniProt entries, as scripts/common.py entrez_of_entries maps them (a symbol to the
    Entrez gene org.Hs.eg.db gives it as its own), over every primary gene name of an entry."""

    def __init__(self, entries: Path, symbol_entrez: Path, cfg: dict):
        own, any_ = {}, defaultdict(list)
        for r in read_tsv(symbol_entrez):
            any_[r['symbol']].append(r['entrez_id'])
            if r['entrez_symbol'] == 'true':
                own[r['symbol']] = r['entrez_id']
        self.human_ids = {e for ids in any_.values() for e in ids}
        self.by_entrez, self.by_symbol, self.gene, self.symbol_of = defaultdict(set), defaultdict(set), {}, {}
        for e_sym, e in own.items():
            self.symbol_of[e] = e_sym
        for r in read_tsv(entries):
            names = [n.strip() for n in r['Gene Names (primary)'].split(';') if n.strip()]
            if not names:
                continue
            self.gene[r['Entry']] = names[0]
            for n in names:
                self.by_symbol[n.upper()].add(r['Entry'])
                e = own.get(n) or (any_[n][0] if len(any_.get(n, [])) == 1 else None)
                if e:
                    self.by_entrez[e].add(r['Entry'])
                    self.symbol_of.setdefault(e, n)
        hist = re.compile(cfg['histone_genes'])
        self.histones = {a for a, g in self.gene.items() if hist.match(g)}
        self.families = {}
        for fam, rx in cfg['histone_families'].items():
            pat = re.compile(rx)
            self.families[fam] = {a for sym, accs in self.by_symbol.items() if pat.match(sym) for a in accs}

    def gene_accessions(self, gene: tuple) -> tuple[set[str], set[str]]:
        """(UniProt entries, symbols) of a PubTator gene: human IDs directly, other species by symbol."""
        ids, name = gene
        accs, syms = set(), set()
        for i in ids:
            if i in self.human_ids:
                accs |= self.by_entrez.get(i, set())
                if i in self.symbol_of:
                    syms.add(self.symbol_of[i])
            elif name:
                accs |= self.by_symbol.get(name.upper(), set())
                syms.add(name.upper())
        if not ids and name:
            syms.add(name.upper())
        return accs, syms


class Mark:
    def __init__(self, name: str, cfg: dict, ref: Reference, root: Path, releases: Path):
        self.name, self.cfg, self.ref = name, cfg, ref
        self.residue = cfg['residue']
        self.table = newest_table(releases, cfg['site_table'])
        rows = read_tsv(self.table)
        acc_col = next(c for c in ('uniprot_accession', 'canonical_UniProtAC') if c in rows[0])
        self.sites = {(r[acc_col], int(r['position'])) for r in rows if r.get('residue', self.residue) == self.residue}
        self.proteins = {a for a, _ in self.sites}
        rx = [re.compile(p if p.startswith('^') else '^' + re.escape(p) + '$') for p in cfg['enzymes_and_readers']]
        self.is_enzyme = lambda sym: any(r.match(sym) for r in rx)
        self.wording = re.compile(cfg['methyl_wording'], re.I)
        adma = cfg.get('adma')
        self.adma = (re.compile(adma['wording'], re.I), set(adma['other_genes'])) if adma else None
        self.curated_pmids, self.curated_dois = set(), set()
        if cfg.get('curated_table') and (root / cfg['curated_table']).exists():
            for r in read_tsv(root / cfg['curated_table']):
                self.curated_pmids.add(r.get('pmid', '').strip())
                self.curated_dois.add(r.get('doi', '').strip().lower())
            self.curated_pmids.discard('')
            self.curated_dois.discard('')

    def match_site(self, acc: str, pos: int) -> tuple[str, int] | None:
        """('exact' | 'histone' | 'offset', UniProt position) of a mutation at pos of acc, or None."""
        if acc in self.ref.histones:
            for p in (pos + 1, pos):
                if (acc, p) in self.sites:
                    return ('histone' if p != pos else 'exact', p)
            return None
        if (acc, pos) in self.sites:
            return ('exact', pos)
        for p in (pos - 1, pos + 1):
            if (acc, p) in self.sites:
                return ('offset', p)
        return None

    def classify(self, summary: dict, d: dict | None) -> dict:
        """The candidate row of a paper from its esummary and read_document (None: not in PubTator3)."""
        r = self.residue
        out = {c: '' for c in COLUMNS}
        out.update(summary)
        out['pmc_full_text'] = 'no'
        out['tier'] = 'other'
        out['adma_flag'] = 'no' if self.adma else ''
        out['histone_flag'] = 'no'
        title = summary.get('title', '')
        if d is None:
            if self.adma and self.adma[0].search(title):
                out['adma_flag'] = 'yes'
            return out
        out['pmc_full_text'] = 'yes' if d['full_text'] else 'no'
        ta_accs, ta_syms = set(), set()
        for g in d['ta_genes']:
            a, s = self.ref.gene_accessions(g)
            ta_accs |= a
            ta_syms |= s
        exact, offset, notes, seen_muts, site_accs = defaultdict(set), defaultdict(set), set(), set(), set()
        for m in d['mutations']:
            wt, pos, alt = m['mut']
            seen_muts.add(m['text'] if m['histone'] else f'{wt}{pos}{alt}')
            if wt != r:
                continue
            # the genes a mutation may belong to, in order: the gene tmVar attached it to, the genes of its passage, the
            # genes of the title and abstract; the first that holds a site at the position is used
            if m['histone']:
                tries = [self.ref.families.get(m['histone'], set())]
            else:
                tries = [set().union(*(self.ref.gene_accessions(([g], ''))[0] for g in m['gene_ids'])),
                         set().union(*(self.ref.gene_accessions(g)[0] for g in m['genes_here'])), ta_accs]
            for cands in tries:
                hits = [(acc, self.match_site(acc, pos)) for acc in sorted(cands & self.proteins)]
                hits = [(acc, h) for acc, h in hits if h]
                if hits:
                    break
            for acc, (kind, upos) in hits:
                gene = self.ref.gene.get(acc, acc)
                if kind == 'offset':
                    offset[f'{gene}:{r}{upos}'].add(f'{r}{pos}{alt} in the paper')
                    continue
                exact[f'{gene}:{r}{upos}'].add(m['text'])
                site_accs.add(acc)
                if kind == 'histone':
                    notes.add(f'{gene}:{r}{pos} in the paper is {r}{upos} in UniProt')
        release = {a for a in ta_accs if a in self.proteins} | site_accs
        enz = lambda a: self.is_enzyme(self.ref.gene.get(a, ''))
        substrates = {a for a in release if not enz(a)}
        text = d['ta_text'] or title
        if exact:
            out['tier'] = 'site'
        elif offset:
            out['tier'] = 'site_offset'
        elif substrates and self.wording.search(text):
            out['tier'] = 'substrate'
        elif any(self.is_enzyme(s) for s in ta_syms) or any(enz(a) for a in release):
            out['tier'] = 'enzyme_only'
        if self.adma:
            others = {s for s in ta_syms if not self.is_enzyme(s) and s not in self.adma[1]}
            if self.adma[0].search(text) and not others and not exact:
                out['adma_flag'] = 'yes'
        hist_named = {a for a in substrates if a in self.ref.histones}
        if (substrates and substrates == hist_named) or (not (substrates - self.ref.histones)
                                                         and any(m['histone'] for m in d['mutations'])):
            out['histone_flag'] = 'yes'
        out['genes_in_release'] = '; '.join(sorted({self.ref.gene.get(a, a) for a in release}))
        out['accessions'] = '; '.join(sorted(release))
        listed = lambda hits: [f'{k} ({", ".join(sorted(v))})' for k, v in sorted(hits.items())]
        out['sites_matched'] = '; '.join(listed(exact))
        out['site_offset'] = '; '.join(listed(offset) + sorted(notes))
        out['mutations_seen'] = '; '.join(sorted(seen_muts))
        return out

    def curated(self, row: dict) -> str:
        if not self.cfg.get('curated_table'):
            return ''
        return 'yes' if row['pmid'] in self.curated_pmids or (row['doi'] and row['doi'].lower() in self.curated_dois) else 'no'


# ---- Files ------------------------------------------------------------------------------------------------------------

def write_tsv(path: Path, columns: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='') as fh:
        w = csv.DictWriter(fh, columns, delimiter='\t', lineterminator='\n', extrasaction='ignore')
        w.writeheader()
        for r in rows:
            w.writerow({c: str(r.get(c, '')).replace('\t', ' ').replace('\n', ' ') for c in columns})


def sort_rows(rows: list[dict]) -> list[dict]:
    rows = sorted(rows, key=lambda r: (r['pub_date'], r['pmid'].zfill(10)), reverse=True)
    return sorted(rows, key=lambda r: TIERS.index(r['tier']))


def window(args, today: dt.date) -> tuple[str, dt.date, dt.date]:
    if args.backfill:
        return 'pdat', dt.date(1800, 1, 1), today
    if args.since:
        return 'edat', dt.datetime.strptime(args.since, '%Y/%m/%d').date(), today
    return 'edat', today - dt.timedelta(days=args.days), today


def run(args, fetch, root: Path = ROOT, today: dt.date | None = None) -> dict:
    today = today or dt.date.today()
    stamp = today.isoformat()
    cfg = json.loads((root / args.config).read_text(encoding='utf-8'))
    ref = Reference(root / cfg['reference']['entries'], root / cfg['reference']['symbol_entrez'], cfg)
    datetype, start, end = window(args, today)
    marks = [m for m in cfg['marks'] if not args.mark or m in args.mark]
    plan, report = {}, {'window': [datetype, start.isoformat(), end.isoformat()], 'marks': {}}
    for name in marks:
        mc = cfg['marks'][name]
        mark = Mark(name, mc, ref, root, root / cfg['releases'])
        seen_path, cand_path = root / mc['seen'], root / mc['candidates']
        seen = {r['pmid']: r for r in read_tsv(seen_path)} if seen_path.exists() else {}
        cands = {r['pmid']: r for r in read_tsv(cand_path)} if cand_path.exists() else {}
        found = sorted(set(search(fetch, query_of(mc['query']), datetype, start, end)), key=int)  # split windows can overlap
        pending = {p for p, r in seen.items() if r['in_pubtator'] != 'yes'}
        todo = sorted(set(found) if args.backfill else (set(found) - set(seen)) | pending, key=int)
        plan[name] = (mark, seen, cands, found, todo)
        log(f'{name}: {len(found)} PubMed hits, {len(todo)} to annotate')
    every = sorted({p for _, _, _, _, todo in plan.values() for p in todo}, key=int)
    summaries = esummary(fetch, every)
    docs = pubtator(fetch, every)
    for name, (mark, seen, cands, found, todo) in plan.items():
        mc = cfg['marks'][name]
        new = []
        for p in todo:
            row = mark.classify(summaries.get(p, {'pmid': p}), docs.get(p))
            old = cands.get(p, {})
            row['first_seen'] = old.get('first_seen') or seen.get(p, {}).get('first_seen') or stamp
            row['decision'] = old.get('decision', '')
            if p not in cands and p not in seen:
                new.append(row)
            cands[p] = row
            seen[p] = {'pmid': p, 'first_seen': row['first_seen'], 'last_checked': stamp,
                       'in_pubtator': 'yes' if p in docs else 'no'}
        for row in cands.values():
            row['already_curated'] = mark.curated(row)
        rows = sort_rows(list(cands.values()))
        write_tsv(root / mc['candidates'], COLUMNS, rows)
        write_tsv(root / mc['seen'], SEEN_COLUMNS, sorted(seen.values(), key=lambda r: int(r['pmid'])))
        tiers = {t: sum(1 for r in rows if r['tier'] == t) for t in TIERS}
        report['marks'][name] = {
            'release_table': mark.table.relative_to(root).as_posix(), 'query_hits': len(found), 'annotated': len(todo),
            'new': len(new), 'not_in_pubtator': sum(1 for p in todo if p not in docs), 'candidates': len(rows),
            'by_tier': tiers, 'full_text': sum(1 for r in rows if r['pmc_full_text'] == 'yes'),
            'adma_flag': sum(1 for r in rows if r['adma_flag'] == 'yes'),
            'histone_flag': sum(1 for r in rows if r['histone_flag'] == 'yes'),
            'proteins_with_site_paper': len({a for r in rows if r['tier'] == 'site'
                                             for s in r['sites_matched'].split('; ')
                                             for a in ref.by_symbol.get(s.split(':')[0].upper(), set()) & mark.proteins}),
            'new_site_and_substrate': [r for r in sort_rows(new) if r['tier'] in ('site', 'site_offset', 'substrate')]}
    return report


def summary_markdown(report: dict, limit: int = 100) -> str:
    lines = [f'# Literature watch ({report["window"][0]} {report["window"][1]} to {report["window"][2]})', '']
    for name, m in report['marks'].items():
        lines += [f'## {name}', '', f'{m["query_hits"]} PubMed hits, {m["new"]} new papers; candidates by tier: '
                  + ', '.join(f'{t} {n}' for t, n in m['by_tier'].items()), '']
        papers = m['new_site_and_substrate']
        if not papers:
            lines += ['No new site or substrate papers.', '']
            continue
        lines += ['| PMID | tier | genes | sites | title |', '|---|---|---|---|---|']
        for r in papers[:limit]:
            title = r['title'][:120].replace('|', '/')
            lines.append(f'| [{r["pmid"]}](https://pubmed.ncbi.nlm.nih.gov/{r["pmid"]}/) | {r["tier"]} | '
                         f'{r["genes_in_release"][:80]} | {(r["sites_matched"] or r["site_offset"])[:80]} | {title} |')
        if len(papers) > limit:
            lines.append(f'\n{len(papers) - limit} more in the candidates file.')
        lines.append('')
    return '\n'.join(lines)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    g = ap.add_mutually_exclusive_group()
    g.add_argument('--backfill', action='store_true', help='all publication dates')
    g.add_argument('--since', help='Entrez date YYYY/MM/DD to today')
    g.add_argument('--days', type=int, default=8, help='the last N days of Entrez dates (default 8)')
    ap.add_argument('--mark', action='append', help='a mark of the config (default: every mark)')
    ap.add_argument('--config', default='config/literature_watch.json')
    ap.add_argument('--summary', default='', help='write a Markdown summary of the new site and substrate papers here')
    args = ap.parse_args()
    t0 = time.monotonic()
    report = run(args, Fetcher(bool(os.environ.get('NCBI_API_KEY'))))
    if args.summary:
        with open(args.summary, 'a', encoding='utf-8') as fh:
            fh.write(summary_markdown(report) + '\n')
    for m in report['marks'].values():
        m['new_site_and_substrate'] = len(m['new_site_and_substrate'])
    report['seconds'] = round(time.monotonic() - t0)
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
