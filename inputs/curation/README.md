# Curated functional experiments

`functional_experiments.tsv` holds one row per experiment and site: what a paper did to a methylarginine (or to a
protein's methylation) and what changed. It is curated by hand from the papers. It is kept apart from the site table
and from every statistic, because a curated list is not a sample of sites. A site can be curated without being a site
of the release: METTL14 R255 is an example, found in mouse cells. `scripts/49_check_functional_curation.py` checks the
table; the roadmap (v1.4.0, item 4) describes the plan for it.

## Columns

| Column | Holds |
|---|---|
| `experiment_id` | `FE` and four digits, never reused |
| `uniprot_accession` | the reviewed human accession, a canonical entry of `../reference/uniprot_human_reviewed_2026_03.fasta` |
| `gene` | its primary gene name |
| `position` | the arginine on that sequence; empty when the experiment is not resolved to one site |
| `region` | for a row without a position, which arginines the experiment concerns |
| `species` | of the cells or protein in the experiment: `human`, `mouse`, `human protein` (recombinant, in vitro) |
| `system` | cells or organism and how they were made, or the in vitro system |
| `writer` | the PRMT the paper names as methylating the site, empty when none |
| `experiment_kind` | a code, below; empty only when the row was read from the abstract alone |
| `perturbation` | what was done, as the paper names it |
| `perturbation_note` | what else the perturbation changes |
| `readout` | what was measured, with its assay where the paper gives it |
| `direction` | of the readout under the perturbation: `increased`, `decreased` or `no_change` |
| `finding` | one sentence, as close to the paper's own words as clarity allows |
| `figure` | where in the paper |
| `reference`, `doi`, `pmid` | the paper |
| `read_from` | `full_text` or `abstract` |
| `curated_on` | date of curation |
| `note` | anything else, such as how a mouse position maps to the human sequence |

## Experiment kinds

| Code | Meaning |
|---|---|
| `methylated_vs_unmethylated` | the same protein or peptide with and without (or with less) methylation, for example from bacteria, from cells treated with a methyltransferase inhibitor, or methylated in vitro |
| `site_mutation` | the arginine mutated; R to K keeps the charge, R to A removes the charge and the side chain, and both remove the methyl group |
| `prmt_inhibitor` | a PRMT inhibitor in cells |
| `prmt_knockdown` | a PRMT knocked down |
| `prmt_knockout` | a PRMT knocked out |
| `correlation` | methylation and a readout measured together, without a perturbation |
| `prediction` | a computational prediction |

## Rules

- **What a row may hold.** Only what the paper shows. Never infer the assay, the direction or the writer.
- **Abstract-only rows.** A row read from the abstract alone says so (`read_from`) and leaves `experiment_kind`
  empty until the full text is read.
- **Mouse positions.** A position from a mouse experiment is given on the human sequence only when the residues
  around it are identical, with the check in `note`.
- **Readouts that are not site-specific.** A PRMT knockdown, knockout or inhibitor changes all of that enzyme's
  substrates, so its readout is not specific to the site. `perturbation_note` says so.

## Literature watch

`scripts/74_literature_watch.py` finds candidate papers for this table and writes them to
`literature_candidates_methylarginine.tsv` and `literature_candidates_methyllysine.tsv`, one row per paper. It writes
nothing to `functional_experiments.tsv`: a person reads each paper and curates it by the rules above. Methyllysine has
no curated table yet; its candidates are kept for when it has one.

- **What it searches.** PubMed, with one query per mark in `../../config/literature_watch.json`. Methylarginine:
  arginine methylation, the methylarginine names (mono-, di-, asymmetric and symmetric dimethylarginine,
  omega-N-methylarginine), arginine methyltransferases, the MeSH heading Protein-Arginine N-Methyltransferases, PRMT1 to
  PRMT9 and CARM1, the readers TDRD3, SMN1 (with methyl or Tudor) and SPF30 (SMNDC1), and the Tudor domain with methyl.
  Methyllysine: lysine methylation, the methyllysine names, lysine methyltransferases and demethylases, the MeSH
  headings Histone-Lysine N-Methyltransferase and Histone Demethylases, SET domain with methyl, the seven-beta-strand
  lysine methyltransferases (METTL, EEF1AKMT, CAMKMT and related names), KDM1 to KDM8 and LSD1, and the chromodomain,
  Tudor, PWWP, MBT and PHD reader domains with methyl.
- **Genes and sites.** PubTator3 annotates each paper (its full text where PMC has it): genes as NCBI Gene IDs and
  protein mutations such as R216K or Arg216Ala. A gene is mapped to the UniProt entries of the newest release's site
  table through org.Hs.eg.db's gene symbols (`../disease/`) and each entry's primary gene names; a gene of another
  species by its symbol. Histone notation such as H3K27M or H4R3A is read as a mutation of that histone.
- **Tiers.** `site`: a mutation of the mark's residue at a site of the release in that protein; a histone position is
  read without the initiator methionine (H3K27 is UniProt K28), noted in `site_offset`. `site_offset`: the same one
  residue away from a site of another protein, as initiator-methionine numbering gives. `substrate`: a release protein
  other than the mark's enzymes and readers is named in the title or abstract, with methylation wording. `enzyme_only`:
  only the enzymes or readers. `other`: none of these.
- **Flags.** `adma_flag` (methylarginine): the abstract is about free ADMA or SDMA and names no gene besides the PRMTs,
  DDAH1, DDAH2, NOS1 to NOS3 and AGXT2, as in studies of plasma ADMA as a cardiovascular marker. `histone_flag`: the
  only release proteins named or mutated are histones. Flagged papers are kept.
- **Runs.** A GitHub Actions workflow (`.github/workflows/literature_watch.yml`) runs it weekly over the last 8 days of
  PubMed's Entrez dates and commits the files to the branch `literature-watch`. `--backfill` searches every year,
  `--since YYYY/MM/DD` from a date. `literature_seen_<mark>.tsv` lists every paper seen, with the date first seen;
  a paper PubTator3 does not hold yet is tried again on the next run.
- **How to curate.** Read the `site` papers first, then `substrate`. Fill `decision` (for example `curated`,
  `rejected` or `later`); a run keeps it, with `first_seen`. `already_curated` says whether the paper's PMID or DOI is in
  `functional_experiments.tsv`. The tier is a pointer, not a finding: check every site against the paper.

Sources: [PubMed E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK25501/) and
[PubTator3](https://www.ncbi.nlm.nih.gov/research/pubtator3/) (Wei et al., Nucleic Acids Res 52:W540–W546 (2024),
[doi:10.1093/nar/gkae235](https://doi.org/10.1093/nar/gkae235)). `NCBI_EMAIL` and `NCBI_API_KEY` are read from the
environment when set.
