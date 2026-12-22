# Small-variant, SV, CNV, PED and HPO normalisation + cohort merges

TALOS, and the tools it runs (GATK SVAnnotate, SVAFotate, `cyvcf2`), expect the input VCFs and PED/HPO file in a
certain format. These scripts normalize and merge per-family files so they are in that format. See below for how to
run each script and what it does.

| Script | In | Out |
|---|---|---|
| `normalize_small_variants.py` | one small-variant VCF (can be joint-called) | normalised VCF |
| `merge_small_variant_cohort.py` | `families.tsv` (`family_id`, `snv_vcf`) | one cohort small-variant VCF |
| `normalize_sv.py` | one family's SV or CNV VCF(s) from one caller | normalised VCF |
| `merge_sv_cohort.py` | `families.tsv` (`family_id`, `sv_vcf`, `cnv_vcf`, `ped`) | one cohort SV/CNV VCF |
| `normalize_ped_hpo.py` | one family's optional PED, optional HPO, and sample ID map | normalised 6-col PED + normalised HPO |
| `merge_ped_cohort.py` | `families.tsv` (`family_id`, `ped`, `hpo`, optional `cohort`, `processed_date`, `seq_type`) | Talos cohort PED (+ optional `cohort_map.tsv`) |

To prepare a cohort for TALOS, normalize each family's small-variant VCF, SV/CNV VCF(s), and PED/HPO files, then merge
them across the cohort. All three cohort merge scripts (`merge_small_variant_cohort.py`, `merge_sv_cohort.py`,
`merge_ped_cohort.py`) accept the same `families.tsv` table (`family_id`, `snv_vcf`, `sv_vcf`, `cnv_vcf`, `ped`, `hpo`,
and optional `cohort`, `processed_date`, `seq_type`; see [`examples/families.tsv`](examples/families.tsv)) and each
reads only the columns it needs. Long-read and short-read samples can be merged together.

## Requirements

- python3 >= 3.7 (standard library only)
- bcftools (`module load bcftools`)
- truvari 5.1.1. The scripts run `$TRUVARI` if set, else `truvari` on PATH.
  On HPF the truvari module does not put truvari on PATH (it only
  prints a `source activate` hint), so point at the executable in its env:
  `export TRUVARI=/hpf/tools/alma8/truvari/5.1.1/bin/truvari`

Every script refuses to overwrite its output, and writes a `.qc.tsv` / `.qc.txt` next to it.

## Small variants

### 1. `normalize_small_variants.py`

```bash
module load bcftools
python normalize_small_variants.py --out OUT.vcf.gz --ref ref.fa --samples S1,S2,S3 IN.vcf.gz
```

- `--ref` defaults to `/hpf/largeprojects/tgnode/sandbox/rkhan/talos/resources/reference/ref.fa` (needs its `.fai`).
  Use the reference Talos uses.
- `--samples` keeps only those samples, in that order (fails if one is missing); default all.
- Outputs: `OUT.vcf.gz` (+ `.tbi`), `OUT.qc.tsv`.

Each VCF is normalized as follows:

- Check the input: FORMAT `GT`, `AD`, `DP` and `GQ` must be defined, and there must be no gVCF or symbolic ALTs
- Keep chr 1–22, X, and Y only, removing alternate and decoy contigs
- Remove DRAGEN `FORMAT/LOD`, which is defined differently between DRAGEN versions and breaks the merge and TALOS
- Remove the GLnexus `MONOALLELIC` filter (PacBio small variants), which marks an allele at an overlapping site that
  could not be joined into one multi-allelic record rather than a quality failure. TALOS drops every non-PASS small
  variant, but these ones are not poor quality so we want to keep: `bcftools annotate -x FILTER/MONOALLELIC`
- Left-align against the GRCh38 reference used by TALOS and split multi-allelic sites into one record per allele:
  `bcftools norm -f ref.fa --check-ref e -m -any`
- Set half-missing genotypes (`./1`, written by GLnexus) to `0/1`, and `./0` to `0/0`. `cyvcf2` treats partial calls as unknown, which would lose those carriers:
  `bcftools +setGT -- -t ./x -n 0`
- Set `FORMAT/AD` to missing (`.`) for a sample whose `AD` does not have one value per allele. Some sources split
  multi-allelic sites without splitting `AD` (seen in hg19 exome liftovers from the crg2 exome pipeline, e.g. `C>T`
  with `AD=2,1,0`), so each allele carries the whole site's values; which one belongs to the record cannot be told,
  and `bcftools merge` refuses them. `GT`, `DP` and `GQ` are kept. Counted in the QC as
  `records_ad_wrong_count_set_missing`
- Remove exact duplicate records: `bcftools norm --rm-dup exact`

### 2. `merge_small_variant_cohort.py`

```bash
module load bcftools
python3 merge_small_variant_cohort.py --table families.tsv --out OUT.vcf.gz --threads 8
```

- `--table`: `families.tsv` (see [`examples/families.tsv`](examples/families.tsv) and `merge_sv_cohort.py` below); its `snv_vcf` column holds the
  `normalize_small_variants.py` outputs, one per family. Extra columns are ignored, and rows with a blank `snv_vcf`
  are skipped and noted in `.qc.txt`. At least two inputs; no sample may be in two of them.
- Outputs: `OUT.vcf.gz` (+ `.tbi`), `OUT.qc.txt`.

The normalized family VCFs are then merged:

- Keep only the fields TALOS reads (FORMAT GT, AD, DP, GQ, and PS, PGT, PID); all INFO fields are dropped
- Merge without re-joining multi-allelic sites, setting a variant absent from a VCF to reference (0/0):
  `bcftools merge -m none -0`
- Recompute the cohort AC, AN, and AF: `bcftools +fill-tags -- -t AC,AN,AF`

## Structural variants

SVs are more complicated, because different callers represent the same event differently, and TALOS expects the SV
VCF to look like GATK-SV output (symbolic ALT alleles, one positive `SVLEN`, `CHR2`/`END2` for breakends, and
male/female cohort frequencies). Each family’s SV VCF and CNV VCF are normalized separately (pbsv, HiFiCNV, DRAGEN
SV, DRAGEN CNV), then all are merged into one cohort VCF. Sawfish writes SVs and CNVs to one VCF, which is normalized
as a whole.

### 3. `normalize_sv.py`

```bash
module load bcftools
module load truvari
TRUVARI=/hpf/tools/alma8/truvari/5.1.1/bin/truvari

python3 normalize_sv.py --caller pbsv       --out FAM.sv.pbsv.vcf.gz        [--samples S1,S2] FAM.pbsv.vcf.gz
python3 normalize_sv.py --caller dragen-sv  --out FAM.sv.dragen-sv.vcf.gz   [--samples ...]   FAM.sv.vcf.gz
python3 normalize_sv.py --caller dragen-cnv --out FAM.cnv.dragen-cnv.vcf.gz [--samples ...]   FAM.cnv.vcf.gz
python3 normalize_sv.py --caller hificnv    --out FAM.cnv.hificnv.vcf.gz    [--samples ...] [--ref ref.fa] \
        hificnv.S1.vcf.gz hificnv.S2.vcf.gz hificnv.S3.vcf.gz        # one per sample (indexed), merged into one family VCF
python3 normalize_sv.py --caller hificnv    --out FAM.cnv.hificnv.vcf.gz    [--samples ...] \
        cnv/FAM.cnv.truvari.merge.fix.CIPOS.vcf                      # or crg2-pacbio's family VCF (same merge)
python3 normalize_sv.py --caller sawfish    --out FAM.sv.sawfish.vcf.gz     [--samples ...] \
        FAM.joint.GRCh38_GIABv3.structural_variants.phased.vcf.gz    # SVs and CNVs in one VCF: give it as sv_vcf
```

- `--caller`: `pbsv`, `dragen-sv`, `dragen-cnv`, `hificnv`, `sawfish`.
- `--samples` keeps only those samples, in that order (fails if one is missing); default all. Optional for every
  caller, including hificnv with several inputs (applied after the family merge). Passing the same list for a
  family's SV and CNV VCFs keeps their sample order the same.
- Several inputs only for `hificnv`; `--ref` is only passed to truvari for that merge (optional).
- Outputs: `OUT.vcf.gz` (+ `.tbi`), `OUT.qc.tsv`; hificnv with several inputs also `OUT.truvari_removed.vcf.gz`.
- `OUT.qc.tsv` holds record counts per stage, output counts per SVTYPE (`out_svtype_*`), and why records were
  dropped or changed (`dropped_*`, `changed_*`). Worth a look after every run.

Normalization for every caller:

- Keep PASS calls on chromosomes 1–22, X, and Y only
- Split multi-allelic sites into one record per ALT for every caller (`bcftools norm -m -any`, e.g. DRAGEN CNV
  `<DEL>,<DUP>` sites and pbsv joint calls with overlapping alleles).
- Remove events shorter than 50 bp. Breakends and insertions of unknown length are kept. Same as `filter_length` in
  CPHI-DRAGEN-anno and crg2-pacbio.
- Set `SVLEN` to one positive integer (a negative value or a list breaks TALOS labels):
  - pbsv and DRAGEN SV write deletions as negative lengths, so the absolute value is used.
  - pbsv sequence-resolved INS/DEL: `SVLEN` and `END` are taken from `REF` and `ALT` (`SVLEN` = the length
    difference; `END` = `POS` for INS, `POS + len(REF) - 1` for DEL, only where pbsv wrote an `END`). pbsv writes
    overlapping alleles as one multi-ALT record with `SVLEN` `Number=.`, so after the split every allele has the first
    allele's `SVLEN` and the unsplit record's `END`. For an unsplit record the values are the same as pbsv's. Changes
    are counted as `changed_svlen_from_alleles_pbsv` and `changed_end_from_alleles_pbsv`.
  - For CNVs, `SVLEN` is recomputed as `END − POS`. HiFiCNV writes `END − POS + 1`, so we correct for that as well.
  - Breakends have no length, so `SVLEN` is removed.
- Breakends: the partner chromosome and position are read from the bracket notation in the ALT (for example
  `N[chr11:30000000[` gives `CHR2=chr11`, `END2=30000000`) and added as `CHR2`/`END2`. This is the GATK-SV
  convention, which SVAnnotate uses to annotate the partner end. Breakends whose partner is on an alternate contig are
  removed.
- Set half-missing genotypes (`./1`, mainly DRAGEN CNV and Sawfish gains) to `0/1`. `cyvcf2` treats partial calls as unknown, which would lose those carriers.
- Per-sample read support as `FORMAT/AD` (reference, alternate reads) and `FORMAT/DP`, defined the same way for every
  caller, from the fields crg2-pacbio and CPHI-DRAGEN-anno report for that caller (see the caller-specific steps).
  The CNV callers (HiFiCNV, DRAGEN CNV) have no read support, so any `AD`/`DP` they write is removed; they keep
  `FORMAT/CN`. A carrier without `AD` on a read-support call is counted in the QC as `changed_carrier_without_ad_<caller>`.
- Remove records where none of the family’s samples carries the ALT.

Caller-specific steps:

- HiFiCNV, merge the per-sample VCFs within a family, as in crg2-pacbio: `bcftools merge -m none`, then
  `truvari collapse --sizemin 50 --sizemax 5000000000 --refdist 4000 --pctsize 0.5 --pctovl 0.5 --pctseq 0 -k common`
- HiFiCNV, clip confidence intervals at the chromosome start: `CIPOS[0] = max(CIPOS[0], 1 − POS)`, so the interval
  does not start before position 1. Similar to crg2-pacbio’s `fix_hifi_cnv_CI.py`.
- HiFiCNV genotype fix CN 0 -> `1/1`, any other call -> `0/1`, and no call in that sample after the family merge ->
  `0/0`. Similar to crg2-pacbio’s `map_CN_to_GT`, but X and Y are treated the same as autosomes (CN 0 -> 1/1,
  otherwise 0/1, Talos will fix hemizygous calls).
- DRAGEN CNV, remove copy-neutral reference blocks (ALT `.`), same as CPHI-DRAGEN-anno.
- DRAGEN CNV, set the SVTYPE from the ALT (`<DEL>` -> DEL, `<DUP>` -> DUP), same as CPHI-DRAGEN-anno does.
- DRAGEN CNV, set a no-call (`./.`) with CN 2 to `0/0`.
- DRAGEN SV, insertions that DRAGEN could not fully assemble have no `SVLEN`, so `SVLEN` = length of
  `INFO/LEFT_SVINSSEQ` + length of `INFO/RIGHT_SVINSSEQ`.
- DRAGEN SV, `AD` = paired-read support (`PR`) + split-read support (`SR`), per allele, and `DP` = reference +
  alternate reads of that `AD`. CPHI-DRAGEN-anno reports `PR` and `SR` separately; a fragment can be counted in both,
  so `AD` can slightly overstate the support. `PR` and `SR` are kept in the family VCF.
- pbsv, `AD` and `DP` as written by pbsv (crg2-pacbio reports the same). If `DP` is missing, `DP` = reference +
  alternate reads of `AD`.
- Sawfish, the SVs and CNVs are in one VCF, and each record's `SVCLAIM` gives its support: `J` breakpoint, `D` depth
  (copy number) only, `DJ` both. Sawfish already merges a junction SV and a CNV of the same event into one `DJ`
  record, so the VCF is not split into SV and CNV parts (as crg2-pacbio does, which puts `DJ` records in both).
- Sawfish, depth-only records (`SVCLAIM=D`) are labelled `sawfish-cnv` for the caller ranking in the cohort merge, and
  a no-call (`./.`) on them is set to `0/0`, as for HiFiCNV.
- Sawfish, remove `<CNV>` records (`SVTYPE=CNV`), intervals where some samples gain and others lose copies, so they
  have no single type.
- Sawfish, `AD` as written by Sawfish, and `DP` = reference + alternate reads of `AD`, as crg2-pacbio does (Sawfish
  writes no `DP`). Depth-only records (`sawfish-cnv`) have no breakpoint reads, so `AD`/`DP` are missing and `CN` is
  the support.
- For Sawfish and DRAGEN SV, `DP` is therefore the number of reads informative at the breakpoints, not the local
  coverage. The alternate fraction `AD[1] / DP` still applies.
- Sawfish and HiFiCNV, `FORMAT/CN` is changed from Float to Integer so it matches the other callers in the merge.

### 4. `merge_sv_cohort.py`

```bash
module load bcftools
module load truvari
TRUVARI=/hpf/tools/alma8/truvari/5.1.1/bin/truvari
python merge_sv_cohort.py --table families.tsv --out cohort/sv_cnv
```

`families.tsv` - tab-separated, header row, one row per family (see [`examples/families.tsv`](examples/families.tsv)
for additional combinations; extra columns such as `snv_vcf`, `hpo`, `cohort`, `processed_date`, and `seq_type` are
ignored, so the same table can be shared with `merge_small_variant_cohort.py` and `merge_ped_cohort.py`):

```
family_id   snv_vcf                  sv_vcf                        cnv_vcf                              ped             hpo                 cohort     processed_date  seq_type
FAM1        /path/FAM1.snv.vcf.gz    /path/FAM1.sv.pbsv.vcf.gz     /path/FAM1.cnv.hificnv.vcf.gz        /path/FAM1.ped  /path/FAM1.hpo.txt  cohort_A   2026-01-15      LR
FAM2        /path/FAM2.snv.vcf.gz    /path/FAM2.sv.dragen-sv.vcf.gz                                     /path/FAM2.ped  /path/FAM2.hpo.txt  cohort_B   2026-02-01      SR
FAM3        /path/FAM3.snv.vcf.gz    /path/FAM3.sv.sawfish.vcf.gz                                       /path/FAM3.ped  /path/FAM3.hpo.txt  cohort_A   2026-02-10      LR
```

- `sv_vcf` / `cnv_vcf`: `normalize_sv.py` outputs; either or both may be empty (if only one is present it is merged on
  its own; families with neither are skipped and noted in `.qc.txt`, e.g. small-variant-only families in a shared
  `families.tsv`). When both are given, a family's SV and CNV VCFs must hold the same samples.
- `ped`: plain PED (tab or space separated; sample in column 2, sex in column 5: 1 male, 2 female, 0 unknown).
  Every VCF sample must be in it; sex is used for `AF_MALE` / `AF_FEMALE`.
- No sample may appear in two families.
- Outputs: `PREFIX.vcf.gz` (final), `PREFIX.collapsed.vcf.gz` (after truvari, missing genotypes still `./.` - keep it
  if families will be added later), `PREFIX.truvari_removed.pass1/2.vcf.gz` (the records truvari folded into
  another), `PREFIX.qc.txt` (counts per stage, records made symbolic, and records by caller x SVTYPE).
- The benchmark (29 families, ~88 samples) is submitted with 2 CPUs, 16G, 12 h.

Cohort merge:

- Keep only the fields shared by every caller and used downstream (INFO `SVTYPE`, `SVLEN`, `END`, `CHR2`, `END2`,
  `CIPOS`, `CIEND`, `IMPRECISE`, `MATEID`; FORMAT `GT`, `CN`, `AD`, `DP`). `AD`/`DP` are only present for the
  read-support callers, and are missing (`.`) for CNV calls.
- Rank the callers pbsv and Sawfish > DRAGEN SV > HiFiCNV and Sawfish depth-only calls > DRAGEN CNV, so that when
  truvari collapses overlapping calls of the same event anywhere in the cohort, an SV call is kept over a CNV call
  (e.g. pbsv over HiFiCNV, as its breakpoints should be more precise), and long read over short read within each.
  Each record’s QUAL is replaced with its caller’s priority (the original is kept in `INFO/ORIG_QUAL`), and truvari
  later keeps the highest-QUAL record of each matched group (`-k maxqual`).
- Combine each family’s SV and CNV VCFs (`bcftools concat -a`), then merge the families (`bcftools merge -m id`). Each
  record is first given a unique ID, so bcftools joins nothing and all matching is left to truvari.
- Collapse matching events across callers and families with `truvari collapse`, in two passes.
   - Pass 1, all records, breakpoint-precise:
     `--sizemin 0 --sizemax 1000000000 --refdist 500 --pctsize 0.7 --pctovl 0 --pctseq 0 -k maxqual`.
   - Pass 2, deletions and duplications of 1 kb or more only:
     `--sizemin 1000 --sizemax 1000000000 --refdist 4000 --pctsize 0.5 --pctovl 0.5 --pctseq 0 -k maxqual`
     (crg2-pacbio’s HiFiCNV settings).
- Set every remaining no-call to reference (`0/0`).
- Compute cohort AC/AN/AF overall and separately for males and females (from PED sex), which the TALOS SV frequency
  filter reads. For each record, AC is the number of ALT alleles and AN the number of called alleles (based on
  genotypes), giving `AC`/`AN`/`AF` for all samples, `AC_MALE`/`AN_MALE`/`AF_MALE` for PED sex 1, and
  `AC_FEMALE`/`AN_FEMALE`/`AF_FEMALE` for PED sex 2: `bcftools +fill-tags -- -S sex.txt -t AC,AN,AF`, where `sex.txt`
  lists each sample with `MALE` or `FEMALE`.
- Convert sequence-resolved long-read calls to symbolic `<DEL>`/`<INS>` alleles. SVAnnotate only accepts symbolic or
  breakend alleles.

## Pedigree and HPO

### 5. `normalize_ped_hpo.py`

```bash
python3 normalize_ped_hpo.py \
    --map FAM.map.tsv \
    --family-id FAM1 \
    --out-ped FAM1.ped \
    --out-hpo FAM1.hpo.txt \
    [--ped raw/FAM1.ped] \
    [--hpo raw/FAM1.hpo.txt] \
    [--force]
```

- `--map`: two tab-separated columns (`original_id<TAB>new_id`), one row per sample to keep (no header; blank and `#`
  lines ignored; see [`examples/ped_map.tsv`](examples/ped_map.tsv)). Output PED rows follow map order.
- **With `--ped`**: renames sample, father, and mother through the map (parents not in the map become `0`), sets
  column 1 to `--family-id`, collapses identical duplicate rows (conflicting duplicates fail), and fails if any mapped
  sample is missing from the PED.
- **Without `--ped`**: assumes an affected singleton (`FAM new_id 0 0 0 2`); the map must have exactly one row.
- **Recoding**: sex (`0/1/2`, `-9/other/unknown/u -> 0`, `male/m -> 1`, `female/f -> 2`) and phenotype (`0/1/2`,
  `-9/unknown -> 0`, `unaffected -> 1`, `affected -> 2`) are forced to `0/1/2`. Unrecognized values fail, and every
  recode is reported on stderr. Output PED is 6 tab-separated columns with no header.
- **With `--hpo`**: extracts all `HP:nnnnnnn` terms regardless of layout and writes one line of unique, sorted,
  comma-separated terms (fails if none are found). **Without `--hpo`**: writes an empty HPO file.
- Leaves identical existing outputs unchanged; refuses to overwrite differing outputs unless `--force`.

### 6. `merge_ped_cohort.py`

```bash
python3 merge_ped_cohort.py --table families.tsv --out cohort/cohort.talos.ped \
    [--cohort-map-out cohort/cohort.cohort_map.tsv] \
    [--force]
```

- Uses `family_id`, `ped`, and `hpo` (plus optional `cohort`, `processed_date`, and `seq_type`) from `families.tsv`
  (see [`examples/families.tsv`](examples/families.tsv)); extra columns such as `snv_vcf`, `sv_vcf`, `cnv_vcf` are
  ignored.
- Validates each family's normalized 6-column PED (`family_id` matches, valid `0/1/2` sex/phenotype, non-zero parents
  exist in the same family, no duplicate sample or family IDs across the cohort).
- Attaches the family's comma-separated `HP:` terms as column 7 on every affected row (`phenotype == 2`); unaffected
  and unknown rows remain 6 columns.
- A blank `hpo` cell or an empty HPO file is allowed (affected rows stay 6 columns, noted in `.qc.txt`). Providing HPO
  terms for a family with no affected rows fails.
- When optional `cohort`, `processed_date`, and/or `seq_type` columns are present and populated, automatically writes
  `<base>.cohort_map.tsv` (`family_id`, `cohort`, plus `processed_date` and/or `seq_type` when those columns are
  present), ready for Talos's `cohort_map` input TSV column / `--cohort_map`. Non-blank `processed_date` values are
  validated as `YYYY-MM-DD`, non-blank `seq_type` values must be one of `LR`, `SR`, `SR_hg19_liftover`,
  `SR_WES_hg19_liftover`, and families with a blank `cohort` fall under `Other` in Talos.
- Outputs: `OUT` (Talos cohort PED, no header), `<OUT>.qc.txt`, and optional `<base>.cohort_map.tsv`.
