# SCCmec Typer
تحليل المحتوى الجيني للكاسيت الخاص بمقاومة الميثسيلين و البيتالاكتام عن طريق بروتين ب ب ب المعدل
  التطبيق  إلى فحص الجينوم او قراءات التسلسل الجينومي القصيرة او القراءات التسلسل الجينومي الطويلة لوجود اي جين من الجينات المكونة للكاسيت و من ثم تصنيفه الى الانواع المصفة عن طريق الجمعية الخاصة بتصنيف SCCmec

A robust, standalone bioinformatics tool for **Staphylococcal Cassette Chromosome mec (SCCmec)** typing in *Staphylococcus aureus* genomes. It uses `minimap2` for fast, accurate alignment and a component-based classification logic (identifying *mec* and *ccr* complexes) to determine the SCCmec type according to the **IWG-SCC** (International Working Group on the Classification of Staphylococcal Cassette Chromosome Elements) guidelines.

## Features
*   **Complete IWG-SCC Coverage**: Supports all **15 approved SCCmec types (I–XV)** plus plasmid-borne mecB.
*   **Scientifically Accurate**: Pair-based ccr complex matching (types 1–9), proper mec complex classes (A, B, C1, C2, D, E), and IS431 orientation analysis for C1/C2 distinction.
*   **Three-Level Confidence Scoring**: Per-gene, per-component, and per-type confidence scores with High/Medium/Low tiers.
*   **IWG-SCC Visualization**: Color-coded SVG cassette diagrams and genomic coordinate maps following IWG-SCC color conventions.
*   **Interactive HTML Reports**: Self-contained HTML reports with embedded SVGs, gene detail tables, and hover tooltips.
*   **Pipeline-Ready JSON**: Enhanced JSON output with confidence scores, assembly metadata, and IWG-SCC designations for downstream integration (e.g., Staphit pipeline).
*   **Fast**: Built on `minimap2` for rapid alignment.
*   **Versatile**: Supports **Assembly** (FASTA), **Long Reads** (Nanopore FASTQ), and **Short Reads** (Illumina Paired-End FASTQ).
*   **Configuration-Driven**: Classification logic defined in `db/rules.json` — add new types by editing a file, not code.
*   **Dockerized**: Fully containerized for easy deployment.

## Supported SCCmec Types

| Type | Designation | mec Class | ccr Type | ccr Genes | Reference Strain |
|------|-------------|-----------|----------|-----------|------------------|
| I | 1B | B | 1 | ccrA1B1 | NCTC10442 |
| II | 2A | A | 2 | ccrA2B2 | N315 |
| III | 3A | A | 3 | ccrA3B3 | 85/2082 |
| IV | 2B | B | 2 | ccrA2B2 | CA05 |
| V | 5C2 | C2 | 5 | ccrC1 | WIS |
| VI | 4B | B | 4 | ccrA4B4 | HDE288 |
| VII | 5C1 | C1 | 5 | ccrC1 | JCSC6082 |
| VIII | 4A | A | 4 | ccrA4B4 | C10682 |
| IX | 1C2 | C2 | 1 | ccrA1B1 | JCSC6943 |
| X | 7C1 | C1 | 7 | ccrA1B6 | JCSC6945 |
| XI | 8E | E | 8 | ccrA1B3 | LGA251 |
| XII | 9C2 | C2 | 9 | ccrC2 | BA01611 |
| XIII | 9A | A | 9 | ccrC2 | 55-99-44 |
| XIV | 5A | A | 5 | ccrC1 | SC792 |
| XV | 7A | A | 7 | ccrA1B6 | NV_1 |

## IWG-SCC designations, composites and fragmented assemblies

Besides `SCCmec_Type`, every result reports:

| Field (TSV / JSON) | Meaning | Examples |
|---|---|---|
| `IWG_Type` / `iwg_type` | Type with IWG-SCC designation; extra ccr complexes appended with `&` | `V(5C2)`, `V(5C2&5)` (second ccrC copy), `VII(5C1&1)`, `nt(9B)` |
| `IWG_Designation` / `iwg_designation` | Designation only | `5C2&5` |
| `Type_Candidates` / `type_candidates` | **All** defined types consistent with the mec class and ccr complexes found | `Type I;Type IV` (class B + ccr1 + ccr2) |
| `Ccr_Copies` / `ccr_copies` | Copies of each ccr complex at distinct loci (overlapping allele hits collapse to one) | `ccr5x2` |
| `Assembly_Limited` / `assembly_limited` | `Yes` when ccr is missing or mec is class D **and** a mec gene lies within 1.5 kb of a contig end | `Yes` |

**Composites.** When several ccr complexes are present, the type is no longer taken from
the first matching rule in `db/rules.json`; all fitting types are listed
(e.g. `Composite (Type I / Type IV)`, `I(1B&2) / IV(2B&1)`). Class A + ccr3 + ccrC
is reported as `III(3A&5) / XIV(5A&3)` — whether the extra ccrC belongs to the
cassette or an adjacent element (e.g. SCCmercury) needs the cassette structure.

**mec class from the mec locus only.** In assembly mode IS431, IS1272, *mecR1* and *mecI*
count toward the mec class only when they lie on the same contig within 15 kb of the
mec gene. IS431/IS1272 copies elsewhere in the genome are ignored (and listed in a
warning); previously they produced false class B / C2 calls such as `nt(5B)`.
If a mec gene sits at a contig end and no class-defining neighbour is present, the class
is `Undetermined (fragmented)` (IWG field e.g. `nt(5?)`) instead of class D.

**Fragmented assemblies.** IS431 copies flanking *mecA* often split short-read
assemblies, leaving *mecA* on a short contig without the downstream IS431 or the ccr
genes. Such calls get status `Partial (Assembly-limited)` (or a warning when a class D
call is made) instead of a confident "no ccr / class D". Type these samples from reads
(`--1 R1 --2 R2`) or a long-read assembly.

**Read-mode fallback.** `--fallback-1 R1 [--fallback-2 R2]` (or ONT reads in `--fallback-1`)
re-types from reads when the assembly result is assembly-limited. The read result is used
when it finds a ccr complex (`Typing_Mode = reads (fallback: assembly-limited)`); the
assembly call is kept in the JSON (`assembly_result`). Read mode has no coordinates, so
IS431 orientation (C1 vs C2) and ccr copy number cannot be resolved there
(e.g. `V(5C2) / VII(5C1)`).

**Estimator agrees with the classifier.** C1 and C2 have the same genes, so gene evidence
alone scored V (5C2) and VII (5C1) as equal full matches. When the classifier has
determined the mec class (from the IS431 copies flanking the mec gene), candidates with a
different class are marked `mec_complex.status = "conflict"`, down-weighted and never
`full_match`. The ccr bonus now also applies to composites (`Type 1 / Type 5`).

**Putative cassette boundaries (`Cassette_Segments`, `DR_Candidates`, `Cassette_Note`).**
orfX (rlmH) is located with a bundled reference (`lib/data/orfX_NCTC8325.fasta`); the last
18 bp of the genome's own orfX are searched downstream (120 kb) as direct repeats.
Repeats with <= 2 mismatches split the region into segments and every mec/ccr locus is
assigned to one, e.g. `seg1(0.0-38.6kb):ccrC1,mecA,ccrC1|seg2(38.6-61.5kb):ccrB1,ccrA1`
— an extra ccr in its own segment is flagged as a likely separate (tandem) SCC element.
All candidates up to 4 mismatches are listed as `offset:mismatches`. This map is
informative only and does not change the type call.

**Elements CSV.** `*_elements.csv` has one row per locus: overlapping hits of different
database alleles are collapsed to the best one (the JSON keeps every hit).

## Installation

### Local Development
1.  Clone the repository:
    ```bash
    git clone https://github.com/alarawms/sccmec_typer.git
    cd sccmec_typer
    ```
2.  Set up the environment (creates `.venv`, installs `pytest`, downloads `minimap2`):
    ```bash
    ./setup_dev.sh
    source .venv/bin/activate
    ```
3.  Install Jinja2 (required for visualization):
    ```bash
    pip install jinja2
    ```

### Docker
Build the image locally:
```bash
docker build -t sccmec_typer .
```

## Usage

The tool accepts assemblies or reads (single or paired-end).

### 1. Assembly Mode
For finished genomes or contigs (FASTA).
```bash
python3 bin/sccmec_typer.py \
  --1 assembly.fasta \
  -d db/sccmec_targets.fasta \
  -o output_prefix
```

### 2. Read Mode (Long Reads / Single-End)
For Nanopore or PacBio reads (FASTQ). The tool automatically detects FASTQ input and switches to read mode.
```bash
python3 bin/sccmec_typer.py \
  --1 reads.fastq \
  -d db/sccmec_targets.fasta \
  -o output_prefix
```

### 3. Read Mode (Paired-End Short Reads)
For Illumina paired-end data.
```bash
python3 bin/sccmec_typer.py \
  --1 reads_R1.fastq \
  --2 reads_R2.fastq \
  -d db/sccmec_targets.fasta \
  -o output_prefix
```

### Pipeline Mode (JSON only, no visualization)
```bash
python3 bin/sccmec_typer.py \
  --1 assembly.fasta \
  -d db/sccmec_targets.fasta \
  -o output_prefix \
  --no-viz
```

### Running with Docker
```bash
docker run --rm -v $(pwd):/data sccmec_typer \
  --1 /data/input.fasta \
  -d /app/db/sccmec_targets.fasta \
  -o /data/output_prefix
```

## Outputs

The tool generates five output files per sample:

| File | Format | Description |
|------|--------|-------------|
| `{prefix}.json` | JSON | Full classification with confidence scores, assembly metadata, and IWG-SCC designation |
| `{prefix}.tsv` | TSV | One-line summary (Sample, Status, mecA, Type, mec Complex, ccr Complex, Genes, Warnings) |
| `{prefix}_elements.csv` | CSV | Per-gene alignment details (coordinates, identity, coverage) |
| `{prefix}_map.svg` | SVG | IWG-SCC color-coded schematic cassette diagram |
| `{prefix}_report.html` | HTML | Interactive report with diagrams, gene table, and confidence scores |

Use `--no-viz` to skip SVG/HTML generation (JSON/TSV/CSV still produced).

### JSON Output Structure

The JSON output includes all data needed for downstream pipeline integration:

```json
{
    "status": "Positive",
    "sccmec_type": "Type IV",
    "designation": "2B",
    "mec_complex": "Class B",
    "ccr_complex": "Type 2",
    "ccr_genes": ["ccrA2", "ccrB2"],
    "mecA_present": true,
    "confidence": {
        "mode": "full",
        "type_level": {"score": 0.92, "tier": "High"},
        "mec_component": {"class": "Class B", "score": 0.99, "tier": "High", "...": "..."},
        "ccr_component": {"type": "Type 2", "score": 0.93, "tier": "High", "...": "..."},
        "per_gene": {"mecA": {"score": 1.0, "tier": "High"}, "...": "..."}
    },
    "assembly": {
        "contigs": ["contig_1"],
        "is_split": false,
        "gene_locations": [{"gene": "mecA", "contig": "contig_1", "start": 28100, "end": 30100, "strand": "+"}]
    }
}
```

### Confidence Scoring

Three levels of confidence assessment:

| Level | Formula | What it measures |
|-------|---------|-----------------|
| **Per-gene** | `0.6 * norm_identity + 0.4 * norm_coverage` | Alignment quality of each detected gene |
| **Per-component** | `(detected/expected) * mean(gene_scores)` | Completeness and quality of mec/ccr complex |
| **Per-type** | `mec_conf * ccr_conf * assembly_penalty` | Overall trust in the SCCmec type assignment |

Tiers: **High** (>0.70), **Medium** (0.40–0.70), **Low** (<0.40)

See `docs/confidence_scoring_methods.md` for full methodology.

### Closest-Type Estimation

When the type cannot be definitively assigned (Unknown, Partial, or Composite), the tool estimates the most likely type(s) using weighted component matching. It also examines **sub-threshold hits** (genes detected at 70–90% identity or 50–80% coverage) to provide evidence for near-miss classifications.

| Gene Category | Weight | Examples |
|---------------|--------|---------|
| Critical (mec gene) | 1.0 | mecA, mecC, mecB |
| High (ccr genes) | 0.8 | ccrA2, ccrB2, ccrC1 |
| Moderate (regulators) | 0.5 | mecR1, mecI |
| Low (IS elements) | 0.3 | IS431, IS1272 |

Top 3 candidates are ranked with a differential diagnosis explaining why each was or wasn't matched.

**JSON output** (for Staphit/Staphit2 integration):
```python
# Quick access for pipeline integration
if result.get("estimation"):
    estimated_type = result["estimation"]["best_guess"]           # e.g., "Type IV"
    designation = result["estimation"]["best_guess_designation"]   # e.g., "2B"
    score = result["estimation"]["best_guess_score"]               # e.g., 0.82
    ruling = result["estimation"]["best_guess_ruling"]             # human-readable
    candidates = result["estimation"]["candidates"]               # top 3 ranked
```

When `estimation` is `null`, the type was either definitively assigned (Positive) or no genes were found (Negative).

**TSV output** adds two columns: `Estimated_Type` and `Estimation_Score` (empty for Positive/Negative results).

## Classification Algorithm

1. **Align** reference gene sequences against the input genome using minimap2
2. **Filter** hits by identity (≥90%) and coverage (≥80%)
3. **Identify mec complex** class (A, B, C1, C2, D, E) from gene presence, IS element markers, and IS431 orientation
4. **Identify ccr complex** type (1–9) from ccr gene pairs (e.g., ccrA1 + ccrB6 = Type 7)
5. **Match** mec + ccr combination to one of the 15 approved SCCmec types
6. **Score** confidence at gene, component, and type levels
7. **Generate** visualization and reports

### The class C2 mec complex requires fusC

SCCmec **type V is defined by its class C2 mec complex**, and that complex *is*
`IS431 - fusC - mecA - mecR1(truncated) - IS431` with the two IS431 copies in
opposite orientation. `fusC` (fusidic-acid resistance protein) is not a passenger
on that complex; it is the feature that separates class C2 from class C1.

`db/rules.json` therefore lists `fusC` in the `required` set for `Class C2`.
An element carrying `mecA` plus oppositely-oriented IS431 copies but **no**
`fusC` is no longer reported as type V. The case is emitted as a warning rather
than passing silently:

```
Class C2-like IS431 orientation without fusC: not SCCmec type V (the class C2
mec complex IS IS431-fusC-mecA; confirm fusC absence independently, e.g.
BLASTN of the assembly against a fusC reference)
```

**Why:** on a 48-sample long-read (ONT) cohort run through staphIT2, three
isolates -- s3 (ST1482), s53 (ST30) and s7 (ST361) -- were typed **Type V** by a
rules set that did not require `fusC`, while an independent BLASTN of the same
fresh assemblies found no `fusC` at >=98% identity. Those were over-calls, not
genuine type V elements. The `fusC` reference target
(`fusC__KF527883.1|V`, the annotated CDS at KF527883.1:22350-22988 from the
SCCfusC element) was added to `db/sccmec_targets.fasta` so the gene can actually
be detected.

The ccr complex call is unaffected -- `ccrC1` / `Type 5` is still reported, so
downstream J-region analysis keeps working on elements the mec complex cannot
type.

## References

- IWG-SCC Guidelines: [Antimicrobial Agents and Chemotherapy, 2009](https://journals.asm.org/doi/full/10.1128/aac.00579-09)
- Current Status of SCCmec: [Antibiotics, 2022](https://www.mdpi.com/2079-6382/11/1/86)
- SCCmec Type XV: [J Antimicrob Chemother, 2022](https://academic.oup.com/jac/article/77/4/903/6510785)

## See Also

- [rpetit3/sccmec](https://github.com/rpetit3/sccmec) — Alternative SCCmec typing tool using BLAST+
