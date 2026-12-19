# Comparative Gene-Family Analysis in Rosaceae - Revisiting My Undergraduate Thesis

This document describes the computational analyses reported in my undergraduate research publication on the caffeoyl-CoA 3-O-methyltransferase (CCoAOMT) family in apple, Chinese white pear, and peach. 

The study combined homology searches, protein-domain checks, phylogenetic analysis, motif analysis, codon-based selection analysis, collinearity, and developmental expression profiles.

The biological question was how candidate CCoAOMT family members differ across these fruit crops, and which candidates might be relevant to fruit development and lignification.

**Publication:** Li, L. et al. (2021). *Identification and Characterization of the CCoAOMT Gene Family in Apple, Chinese White Pear, and Peach*. Journal of the American Society for Horticultural Science, 146(3), 184–195. [Read the paper](https://doi.org/10.21273/JASHS04950-20).

This README includes:
- The original published workflow.
- A proposed modern approach to the same research question.
The original sections describe the methods and results reported in the 2021 paper. In my original work, I mainly used graphical user interfaces (GUIs) and web-based tools.
The proposed sections describe a modern command-line workflow for learning and future reanalysis.
**The proposed workflow has not yet been run on the original study datasets. See [Current development status](#current-development-status) for the limited checks completed so far.**


# Workflow overview
1. Collect reference genomes, predicted proteins, and gene annotations.
2. Identify candidate family members using BLASTP and CD-Search.
3. Describe protein properties and infer phylogenetic relationships.
4. Examine recurring protein-sequence motifs using MEME.
5. Test codon-based models of selection using CLUSTALW, PAL2NAL, and PAML.
6. Identify collinear gene pairs using MCScanX.
7. Examine candidate-gene expression during fruit development.

## Original vs. Proposed methods
| Module | Original workflow (2021) | Proposed modern workflow |
|---|---|---|
| Candidate identification | BLASTP and CD-Search | Reviewed representative proteins, command-line BLASTP, optional HMMER and candidate review |
| Phylogenetic analysis | MEGA 5.0 (NJ), PhyML 3.0 (ML) | MAFFT, alignment review and IQ-TREE 2 |
| Motif analysis | MEME | MEME with documented parameters and motif review |
| Selection pressure | CLUSTALW, PAL2NAL and PAML | Reviewed protein/CDS mapping, codon alignment and PAML model comparisons |
| Collinearity | MCScanX | Whole-proteome BLASTP, reviewed gene positions and MCScanX |
| Developmental expression | Published developmental expression data | Data provenance checks and analysis appropriate to each dataset |

The original workflow follows the published study. Page references below use journal pagination: p. 184 is PDF page 1.

All modern modules are proposed. The original paper's results are kept separate from the new analysis plan. 



## 00. Source data preparation
### Original study (2021)
The source data were obtained from public databases.
**Source:** Material and Methods, pp. 185–186.
| Input | Source reported in the paper | Use |
| --- | --- | --- |
| Chinese white pear genome, proteins, and annotations | GigaDB; Wu et al. (2013) | Candidate identification and genomic positions |
| Apple genome, proteins, and annotations | Apple Genome and Epigenome database, AGE version 1.1; Daccord et al. (2017) | Candidate identification and genomic positions |
| Peach genome, proteins, and annotations | Genome Database for Rosaceae; Jung et al. (2019) | Candidate identification and genomic positions |
| Arabidopsis reference protein | NCBI accession `NP_564916.2` | Query for homology searches |
| Arabidopsis protein set | TAIR | Identify additional comparison sequences for phylogenetic analysis |
| Developmental expression data | Pear data cited to Wu et al. (2013); peach `GSE71561`; apple runs `SRR9291270` and `SRR9291271` | Examine expression profiles within each species |
***These are the sources and identifiers printed in the paper. This documentation update has not downloaded or revalidated the historical datasets. Complete assembly and annotation release information is not reported consistently across species.***


### Proposed modern workflow
MEME, MCScanX, PAL2NAL and PAML are required only for their corresponding optional analyses.
This is a proposed environment setup. Installation and software compatibility have not yet been tested.
#### Create a Conda environment
```bash
# Install core software
conda create --prefix ./env \
  -c conda-forge \
  -c bioconda \
  --strict-channel-priority \
  python blast mafft "iqtree=2"

# Activate conda environment
conda activate ./env

# Check dependencies
python --version
blastp -version
mafft --version
iqtree2 --version

# Optional: install HMMER for profile searches
conda install -c conda-forge -c bioconda --strict-channel-priority hmmer
```

#### Create directories
```bash
mkdir -p data/source data/proteins data/reference metadata logs \
  results/input results/search results/review \
  results/alignment results/tree
```

#### Download and prepare source data
The following files are required for the proposed workflow:
| File | Required content |
|---|---|
| `data/proteins/SP_A.faa`, `SP_B.faa`, `SP_C.faa` | Annotated protein sequences |
| `metadata/SP_A.representatives.tsv`, and equivalent files for B/C | Reviewed gene, transcript and protein ID mapping |
| `data/reference/queries.faa` | Reference proteins for homology searches |
| `data/reference/family.hmm` | Optional curated HMM profile |
| Matching genome, CDS and annotation files | Required for collinearity and codon-based analyses |

`SP_A`, `SP_B` and `SP_C` are placeholder species labels used consistently throughout the workflow.
Download the genome assemblies, protein sequences, CDS and matching gene annotations from the selected public databases.
```bash
# Example download command
# Replace DIRECT_DOWNLOAD_URL and FILE_NAME with the actual values.
# curl -fL "DIRECT_DOWNLOAD_URL" -o "data/source/FILE_NAME"
```
Record the data sources, accession numbers and annotation versions before analysis.
Use matching genome and annotation releases.


### Prepare representative protein sequences
#### Prepare the gene–transcript–protein mapping
Use gene–transcript–protein relationships recorded in the annotation. Do not infer gene membership from ID suffixes such as `.1` or `.2` alone.

Choose one representative protein per gene. Prefer complete, well-supported coding models. The longest isoform can be used as a fallback, but sequence length alone does not indicate annotation quality.

Example mapping table (`metadata/SP_A.representatives.tsv`):

```text
gene_id	transcript_id	protein_id
gene001	transcript001	protein001
gene002	transcript002	protein002
```

**Pending:** Generate and review the mapping table using the actual annotation files. The extraction method depends on the annotation format. The Python helper below requires this table as input.

#### Generate representative FASTA files and retain the ID map
The proposed commands require `modern_scripts/fasta_tools.py`, which is not included in this repository.
```bash
# --species: prefix the analysis IDs with the species label
# --proteins: original annotated protein FASTA
# --mapping: reviewed gene/transcript/protein mapping
# --out-prefix: prefix for the representative FASTA and ID map
for species in SP_A SP_B SP_C; do
  python3 modern_scripts/fasta_tools.py prepare \
    --species "$species" \
    --proteins "data/proteins/${species}.faa" \
    --mapping "metadata/${species}.representatives.tsv" \
    --out-prefix "results/input/${species}" \
    > "logs/${species}.prepare.json" || exit 1
done

# Check the representative FASTA counts before merging.
grep -c '^>' results/input/SP_A.faa results/input/SP_B.faa results/input/SP_C.faa

# Combine representative proteomes for the optional profile and collinearity searches.
cat results/input/SP_A.faa results/input/SP_B.faa results/input/SP_C.faa \
  > results/input/all_representatives.faa
```

The Python helper checks duplicate IDs, missing proteins, repeated gene selections and unsupported sequence characters, including stop characters and gaps. It adds species prefixes to protein IDs (e.g. `SP_A__protein001`) and generates an ID mapping table. The protein sequences remain unchanged.

**Check:** representative protein counts, sequence completeness and ID mapping back to the source annotation. Do not merge different genes solely because they encode identical proteins.



## 01. Candidate identification
```mermaid
flowchart TD
    subgraph Original["Original workflow (2021)"]
        A1[Annotated protein sequences] --> A2[BLAST databases]
        A2 --> A3[BLASTP: E-value ≤ 1e-10]
        A3 --> A4[Candidate proteins]
        A4 --> A5[CD-Search: PF01596]
        A5 --> A6[Candidate family members]
        A6 --> A7[Protein characterization]
    end

    subgraph Modern["Proposed modern workflow"]
        B1[Annotated protein sequences] --> B2[Gene-transcript-protein mapping]
        B2 --> B3[Representative proteomes]
        B3 --> B4[BLASTP: E-value ≤ 1e-10]
        B3 -.-> B5[Optional HMMER search]
        B4 --> B6[Combined candidate IDs]
        B5 -.-> B6
        B6 --> B7[Extract candidate sequences]
        B7 --> B8[CD-Search and candidate review]
        B8 --> B9[Accepted candidate IDs]
        B9 --> B10[Reviewed candidate family members]
    end

    classDef new fill:#dbeafe,stroke:#64748b,color:#172554;
    class B2,B3,B5,B6,B7,B9 new;
```
### Original workflow (2021)
**Source:** Material and Methods, p. 185; Results, p. 186; Table 1, p. 187.
- Construct protein-sequence databases for the three fruit crops.
- Search using the Arabidopsis query protein with BLASTP and retain hits with E-value ≤ `1e-10`.
- Check candidate proteins with NCBI CD-Search for the Methyltransf_3 domain, `PF01596`.
- Summarise protein length, molecular weight, isoelectric point, and predicted transmembrane helices.
This identifies candidates under the study's sequence-similarity and domain criteria. It does not establish the biochemical activity of every candidate protein. The paper does not specify the tools used for all protein-property calculations.


### Proposed modern workflow
#### BLASTP search against each representative proteome
Use experimentally supported references where possible, and include references covering relevant family diversity. For a historical comparison, `NP_564916.2` is the paper's query accession; its current sequence and annotation must be checked before reuse.

##### Construct protein databases
```bash
# -in: representative protein FASTA
# -dbtype prot: create a protein database
# -out: database prefix
for species in SP_A SP_B SP_C; do
  makeblastdb \
    -in "results/input/${species}.faa" \
    -dbtype prot \
    -out "results/search/${species}" \
    > "logs/${species}.makeblastdb.log" 2>&1 || exit 1
done
```
Inspect the database logs before searching.

##### Search with BLASTP
```bash
# -query: reference protein sequences
# -db: target protein database
# -evalue: E-value threshold for reporting hits
# -max_target_seqs: maximum number of target sequences retained per query
# -num_threads: number of CPU threads
# -outfmt 6: tabular output without a header
# -out: output file
for species in SP_A SP_B SP_C; do
  # Count protein sequences by counting FASTA headers.
  # grep returns a nonzero exit status if there are no matching headers.
  target_count=$(grep -c '^>' "results/input/${species}.faa") || exit 1
  blastp \
    -query data/reference/queries.faa \
    -db "results/search/${species}" \
    -evalue 1e-10 \
    -max_target_seqs "$target_count" \
    -num_threads 4 \
    -outfmt '6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore qcovhsp' \
    -out "results/search/${species}.blast.tsv" \
    2> "logs/${species}.blast.log" || exit 1
done

# Inspect the tabular hits (one species as an example).
head results/search/SP_A.blast.tsv
# Column 2 is the subject ID. Combine hits and remove duplicate IDs.
# LC_ALL=C: use a consistent sorting locale.
cat results/search/SP_A.blast.tsv results/search/SP_B.blast.tsv \
  results/search/SP_C.blast.tsv \
  | cut -f 2 | LC_ALL=C sort -u > results/search/blast.ids.txt
```
BLAST output fields, in column order:
| Field | Meaning |
| --- | --- |
| `qseqid`, `sseqid` | Query and subject sequence IDs |
| `pident`, `length` | Percentage identity and alignment length |
| `qlen`, `slen` | Full query and subject sequence lengths |
| `qstart`, `qend` | Alignment coordinates in the query |
| `sstart`, `send` | Alignment coordinates in the subject |
| `evalue`, `bitscore` | Expect value and bit score |
| `qcovhsp` | Query coverage per high-scoring segment pair (HSP) |

The E-value threshold is kept for comparison with the original study. It is only a starting criterion for candidate identification. Set the target limit to the number of proteins in the database to avoid a small hit cap. Keep alignment lengths and coverage for review. `qcovhsp` describes query coverage for each HSP, not full subject coverage. Keep multiple hits when searching for family members. [BLAST+ options](https://www.ncbi.nlm.nih.gov/books/NBK279684/).

#### Profile search (optional)
For the CCoAOMT-like family, start by checking the `PF01596` domain used in the original study. The domain alone cannot confirm enzyme activity. Obtain a suitable profile from the selected Pfam/InterPro release. Other gene families may require different domains and thresholds.
```bash
# --cpu: number of worker threads
# --cut_ga: use curated gathering thresholds (only if present in the profile)
# --tblout: sequence-level hits
# --domtblout: domain-level hits
hmmsearch \
  --cpu 4 \
  --cut_ga \
  --tblout results/search/family.hits.tbl \
  --domtblout results/search/family.domains.tbl \
  data/reference/family.hmm \
  results/input/all_representatives.faa \
  > logs/family.hmmsearch.log

# Extract sequence-level hits that pass the profile's reporting thresholds.
# !/^#/ excludes comment lines; NF skips empty lines; $1 is the target ID.
# awk handles variable whitespace in the HMMER table.
awk '!/^#/ && NF {print $1}' results/search/family.hits.tbl \
  | LC_ALL=C sort -u > results/search/hmm.ids.txt

# Union of BLAST and HMMER candidate IDs (not yet accepted family members).
cat results/search/blast.ids.txt results/search/hmm.ids.txt \
  | LC_ALL=C sort -u > results/search/candidate.ids.txt
```

Combine the BLAST and HMMER hits to create a candidate list. Hits found only by HMMER may be distant homologs or proteins that share a domain. Hits found only by BLAST may be partial or need further checks. Review both types of hits before accepting or excluding them. Check domain boundaries and profile coverage in `family.domains.tbl`. If the profile lacks a GA threshold, choose and justify another threshold. [HMMER manual](https://manpages.ubuntu.com/manpages/noble/man1/hmmsearch.1.html).

If skipping HMMER, explicitly create the candidate list from BLAST instead:
```bash
cp results/search/blast.ids.txt results/search/candidate.ids.txt
```

#### Review and extract candidates
```bash
# --fasta: source protein FASTA
# --ids: list of exact analysis IDs, one per line
# --output: extracted FASTA (complete records, including multiline sequences)
python3 modern_scripts/fasta_tools.py extract \
  --fasta results/input/all_representatives.faa \
  --ids results/search/candidate.ids.txt \
  --output results/review/candidates.faa
# Check the number of extracted candidate records.
grep -c '^>' results/review/candidates.faa
```

Review candidates with CD-Search or the selected annotation resource. Record `analysis_id`, gene ID, BLAST evidence, domain evidence, sequence completeness, decision and reason in a table. Save the exports and database versions. Check the annotation and genomic context of short or unusual sequences before excluding them.

Create `metadata/accepted.ids.txt` manually after review, containing accepted analysis IDs, one per line. Retain uncertain candidates in the review table. If no candidates pass, stop and examine the input/search rather than proceeding to alignment.

```bash
python3 modern_scripts/fasta_tools.py extract \
  --fasta results/input/all_representatives.faa \
  --ids metadata/accepted.ids.txt \
  --output results/review/family.accepted.faa
# Check the number of accepted protein records.
grep -c '^>' results/review/family.accepted.faa
```

**Check:** candidate proteins are distinct from validated functional enzymes; preserve that distinction in labels and conclusions.

#### Overview of downstream phylogenetic and motif analyses
The accepted candidate protein sequences serve as the common starting point for phylogenetic analysis and optional motif analysis. The resulting tree and motif distributions can be visualized together.

```text
          Accepted candidate proteins
                       │
         ┌─────────────┴─────────────┐
         ↓                           ↓
 Add reference proteins        MEME (optional)
         ↓                           ↓
       MAFFT                  Motif distribution
         ↓                           │
      IQ-TREE                        │
         │                           │
         └─────────────┬─────────────┘
                       ↓
          Comparative visualization
```





## 02. Phylogenetic analysis
### Original workflow (2021)
**Source:** Material and Methods, p. 185; Results, p. 186; Fig. 1, p. 188. 
- Perform multiple sequence alignment and construct a phylogenetic tree in MEGA 5.0.
  - Tree-building method: Neighbour-joining (NJ).
  - Substitution model: Poisson model.
  - Missing data treatment: Pairwise deletion.
  - Branch support: 1,000 bootstrap replicates.
- Include Arabidopsis sequences, described in the paper as the outgroup.
- Perform maximum-likelihood (ML) analysis using PhyML 3.0 as an additional check.
**Reported results:**
- 35 candidate protein sequences from the three fruit crops and 13 Arabidopsis sequences were included in the displayed tree.
- The sequences were divided into two main groups (A and B).
- Group A was further divided into four subgroups (A1–A4).
**Note:** The PhyML model, full settings, and verification output are not supplied in the main article. The published groups should not automatically be treated as independently validated orthogroups.


### Proposed modern workflow
```text
Accepted candidate proteins + Reference proteins
                         │
                         ↓ cat
              Combined protein FASTA
                         │
                         ↓ MAFFT
                Raw protein alignment
                         │
                         ↓ Alignment quality check
                  Analysis alignment
                         │
                         ↓ IQ-TREE 2
               Maximum-likelihood tree
                   + Branch support
```
#### Prepare protein sequences for phylogenetic analysis
- Combine accepted candidate proteins with reviewed reference proteins.
- Ensure that all sequence IDs are unique.
- Select a suitable homologous outgroup if rooting is needed.

```bash
# Input:
# family.accepted.faa: accepted candidate protein sequences.
# tree_references.faa: reference protein sequences.

# Output:
# family.with_references.faa: combined protein sequences for alignment.
cat results/review/family.accepted.faa data/reference/tree_references.faa \
  > results/alignment/family.with_references.faa
```

#### Multiple sequence alignment (MSA) using MAFFT
Align protein sequences to establish homologous residue positions for phylogenetic inference.
```bash
# Input:
# family.with_references.faa: unaligned protein sequences.
# --auto: automatically select an alignment strategy.
# --thread: number of computational threads.

# Output:
# family.raw.aln.faa: protein multiple sequence alignment in FASTA format.
# family.mafft.log: diagnostic messages.
mafft --auto --thread 4 \
  results/alignment/family.with_references.faa \
  > results/alignment/family.raw.aln.faa \
  2> logs/family.mafft.log
```

#### Alignment quality check
- Inspect conserved regions, long insertions, fragments and ambiguous regions.
- Consider alternative alignment strategies if necessary.
- Trimming does not necessarily improve phylogenetic inference.
- If trimming is performed, document the method and retain the raw alignment and column mask.
```bash
# Retain the full alignment if no trimming is needed.
cp results/alignment/family.raw.aln.faa results/alignment/family.analysis.aln.faa
```
`family.analysis.aln.faa` is the final alignment used for tree inference.
[MAFFT manual](https://mafft.cbrc.jp/alignment/software/manual/manual.html).

#### Maximum-likelihood (ML) tree inference using IQ-TREE 2
Infer phylogenetic relationships among protein sequences and assess branch support.
```bash
# Input:
# family.analysis.aln.faa: reviewed protein sequence alignment.

# -s: multiple sequence alignment
# -st AA: amino-acid sequence data
# -m MFP: model selection followed by tree inference
# -B 1000: 1000 ultrafast bootstrap replicates
# -bnni: further optimize bootstrap trees using nearest-neighbour interchange
# -alrt 1000: 1000 SH-aLRT replicates for branch support
# -seed: random seed
# -T: number of threads
# --prefix: output file prefix

# Output:
# family.treefile: inferred ML tree with branch support in Newick format.
# family.iqtree: analysis report, including model selection and results.
# family.log: execution log.
iqtree2 \
  -s results/alignment/family.analysis.aln.faa \
  -st AA \
  -m MFP \
  -B 1000 \
  -bnni \
  -alrt 1000 \
  -seed 20261210 \
  -T 4 \
  --prefix results/tree/family
```

**Check:**
- Selected substitution model and convergence.
- Tree topology and branch support values.
- Consistency between phylogenetic relationships and domain evidence.

Retain the analysis report, log and checkpoint files. These parameters are proposed settings.

[IQ-TREE tutorial](https://iqtree.github.io/doc/Tutorial).

**Note:** A gene tree is not necessarily a species tree. Clustering alone does not establish one-to-one orthology or duplication timing.





## 03. Motif analysis
### Original workflow (2021)
**Source:** Material and Methods, p. 185; Results, p. 186; Fig. 3, p. 189.
- Use MEME to identify recurring amino-acid sequence motifs.
- Display motif distributions alongside the phylogenetic tree to compare candidate proteins.
**Reported results:**
- 12 motifs were identified with different distributions among protein sequences.
**Note:** The predicted motifs do not necessarily represent experimentally validated functional regions. The complete MEME parameters are not reported in the original paper.


### Proposed modern workflow (optional)
#### Conserved motif identification using MEME
Identify recurring sequence motifs and compare their distributions among candidate proteins. Review known domain architectures before motif analysis.
```bash
# Input:
# family.accepted.faa: accepted candidate protein sequences.

# -protein: amino-acid sequences
# -mod zoops: zero or one occurrence of each motif per sequence
# -nmotifs: maximum number of motifs to identify
# -minw / -maxw: minimum / maximum motif width in amino acids
# -oc: output directory (may overwrite existing output files)

# Output:
# meme.html: interactive motif analysis report.
# meme.txt: text-format motif results.
# meme.xml: machine-readable motif results.
meme results/review/family.accepted.faa \
  -protein \
  -mod zoops \
  -nmotifs 10 \
  -minw 6 \
  -maxw 50 \
  -oc results/meme
```

**Check:**
- Motif significance and sequence logos.
- Motif distribution and positions among proteins.
- Motif redundancy and sensitivity to parameter choices.
- Correspondence with known domains or functional residues.

**Note:** The ZOOPS model allows at most one occurrence of each motif per protein. Consider a different occurrence model if repeated motifs are expected.
These parameters are proposed settings, not parameters recovered from the original study.
[MEME documentation](https://meme-suite.org/meme/doc/meme.html?doc_type=cmd).





## 04. Selection pressure
### Original workflow (2021)
**Source:** Material and Methods, pp. 185–186; Results, p. 187; Table 2, p. 190. See [Source limitations](#source-limitations) below.
- Perform multiple sequence alignment using CLUSTALW.
- Generate a codon alignment from the protein alignment and corresponding coding sequences (CDS) using PAL2NAL.
- Use the phylogenetic tree and PAML codon models (M0, M3, M7 and M8) for each sequence group.
- Perform likelihood-ratio tests (LRTs):
  - M0 vs. M3: variation in selection pressure among codon sites.
  - M7 vs. M8: evidence of positive selection.
**Reported results:**
- M0 dN/dS estimates were below one in all five groups.
- No reliable positively selected sites were reported.
**Note:** Failure to detect positive selection does not demonstrate its absence. Inconsistencies between Table 2 and the main text require the original model outputs to resolve.


### Proposed updated workflow
```text
Original (2021)              Proposed modern workflow

Selected sequences           Reviewed homologous sequences
       ↓                              ↓
   CLUSTALW                         MAFFT
       ↓                              ↓
    PAL2NAL                         PAL2NAL
       ↓                              ↓
       │                       Codon alignment QC   ← NEW
       ↓                              ↓
     PAML                           PAML
       ↓                              ↓
       │                       Convergence check    ← NEW
       ↓                              ↓
Likelihood-ratio tests       Likelihood-ratio tests
       ↓                              ↓
  Interpretation             Interpretation + evidence review
```
The proposed workflow retains the original PAML models but uses command-line tools and explicit model-control files to improve reproducibility.

#### Prepare coding sequences (CDS)
- Select a suitable set of homologous genes for selection analysis.
- Retrieve the corresponding CDS using the protein ID mapping table.
- Check reading frames, translation, sequence completeness and genetic code.

#### Generate a codon alignment using PAL2NAL
- Generate and review a protein alignment.
- Back-translate the protein alignment using the corresponding CDS.
- Preserve the correspondence between amino acids and codons during alignment masking.

**Input:** Protein alignment and matching CDS.

**Output:** Codon alignment for PAML.

**Check:** Sequence divergence, alignment quality, possible recombination and gene-tree relationships before fitting codon models.

#### Fit codon models using PAML (CODEML)
**Input:**
- Reviewed codon alignment.
- Phylogenetic tree with matching sequence IDs.
- Model-specific `codeml.ctl` files.

| Model | Description |
|---|---|
| M0 | One dN/dS ratio across all sites |
| M3 | Discrete categories of dN/dS ratios across sites |
| M7 | Beta distribution of dN/dS ratios between 0 and 1 |
| M8 | Beta distribution with an additional category allowing dN/dS > 1 |
- Fit the models using the same sequence set and alignment sites.
- Run each model in a separate output directory.
- Repeat runs with different starting values and check convergence.

#### Compare models and interpret selection pressure
| Model comparison | Purpose |
|---|---|
| M0 vs. M3 | Test for variation in selection pressure among sites |
| M7 vs. M8 | Test for evidence of positive selection |

**Check:**
- Model log likelihoods and parameter counts.
- Likelihood-ratio test statistics and p-values.
- Estimated dN/dS ratios and candidate positively selected sites.
- Multiple-testing correction if applicable.

**Note:** An estimated dN/dS ratio above one alone is insufficient to establish positive selection.
The modern analysis has not yet been performed. Model-control files will be prepared after selecting and reviewing the sequence groups and defining the biological question.
[PAML tutorial](https://github.com/abacus-gene/paml-tutorial).






## 05. Collinearity analysis
### Original workflow (2021)
**Source:** Material and Methods, p. 186; Results, pp. 187–189; Table 3, p. 191; Fig. 4, p. 190.
- Obtain protein sequence similarity information and annotated gene positions.
- Perform pairwise comparisons among apple, Chinese white pear and peach using MCScanX.
- Identify collinear gene pairs associated with the candidate gene family.
**Reported results:**
- 12 family-associated collinear gene pairs were identified:
  - Apple–Pear: 8 pairs.
  - Apple–Peach: 2 pairs.
  - Pear–Peach: 2 pairs.
**Note:** These are gene-pair counts, rather than counts of unique genes.


### Proposed modern workflow
```text
    Apple / Pear / Peach
              ↓
 Gene–transcript–protein mapping    ← NEW
              ↓
 Representative protein selection   ← NEW
              │
      ┌───────┴──────────┐
      ↓                  ↓
 Combined whole       Gene position
   proteomes             mapping
      ↓                  ↓
  makeblastdb       MCScanX-format GFF
      ↓                  │
All-against-all BLASTP    │
      ↓                  ↓
  all.blast           all.gff
      │                  │
      └────────┬─────────┘
               ↓
       Input consistency check      ← NEW
               ↓
            MCScanX
               ↓
   Within- and between-species
        collinear blocks            ← CHANGED
               │
               │    Accepted candidate IDs
               │              │
               └──────┬───────┘
                      ↓
     Family-associated collinear pairs
```
#### Prepare gene positions
Use representative whole proteomes rather than only candidate family proteins to detect genome-wide collinear blocks.

Prepare `metadata/all_genes.mcscanx.gff` from the original annotations and the reviewed gene–protein ID mapping.

Required format (tab-separated, without a header):
```text
chromosome	analysis_id	start	end
```

- Use distinct species prefixes for chromosome IDs (e.g. `aa1`, `bb1`, `cc1`).
- Use consistent genomic coordinates.
- Ensure that analysis IDs match the representative protein FASTA.
- Check for missing positions and duplicate gene entries.

**Pending:** Generate the gene position table from the actual annotation files.
```bash
mkdir -p results/synteny
cp metadata/all_genes.mcscanx.gff results/synteny/all.gff

# Check the four-column gene position table.
head results/synteny/all.gff
```

#### Construct a protein database
```bash
# Input:
# all_representatives.faa: combined representative whole proteomes.

# -in: input protein FASTA
# -dbtype prot: protein database
# -out: database prefix
makeblastdb \
  -in results/input/all_representatives.faa \
  -dbtype prot \
  -out results/synteny/all_db \
  > logs/synteny.makeblastdb.log 2>&1
```

#### All-against-all BLASTP
Identify protein sequence similarities within and between species using the combined representative proteomes as both query and target.
```bash
# -- Input --
# Query: all_representatives.faa
# Database: all_db

# -evalue: E-value threshold
# -max_target_seqs: maximum number of target sequences retained per query
# -num_threads: number of computational threads
# -outfmt 6: standard 12-column BLAST tabular output

# Output:
# all.blast: protein similarity information for MCScanX.
blastp \
  -query results/input/all_representatives.faa \
  -db results/synteny/all_db \
  -evalue 1e-5 \
  -max_target_seqs 20 \
  -num_threads 4 \
  -outfmt 6 \
  -out results/synteny/all.blast \
  2> logs/synteny.blast.log
```
The E-value threshold and target limit are proposed settings for collinear block detection. Assess sensitivity to these parameters if necessary.

#### Detect collinear blocks using MCScanX
Combine protein sequence similarity with genomic positions to identify collinear blocks.
```bash
# Input:
# all.gff: gene positions.
# all.blast: protein similarity information.

# Output:
# all.collinearity: detected collinear blocks and gene pairs.

# MCScanX reads both input files using the shared prefix "all".
MCScanX results/synteny/all > logs/mcscanx.log 2>&1
```

**Check:**
- Gene ID consistency between `.gff` and `.blast`.
- Collinear block support and assembly fragmentation.
- Within-species and between-species collinear relationships.

Identify collinear gene pairs involving the accepted candidate family members.

**Note:** Collinearity provides evidence about genomic context and evolutionary relationships. It does not independently establish gene function or a specific whole-genome duplication (WGD) origin.
[MCScanX documentation](https://plantgenome.uga.edu/mcscanx).

#### Optional extension: genome-wide orthology analysis
[OrthoFinder](https://github.com/OrthoFinder/OrthoFinder) can be used for broader orthology and gene duplication analyses if required by the research question.





## 06. Developmental expression
### Original workflow (2021)
```text
Published developmental expression data
                    ↓
     Extract candidate-gene expression
                    ↓
      Compare developmental stages
                    ↓
        Visualize expression patterns
                    ↓
       Biological interpretation
```
**Source:** Material and Methods, p. 186; Results, p. 189; Figs. 5–6, pp. 191–192; Tables 4–5, p. 192; Table 6 and Discussion, p. 193.
| Species | Developmental sampling reported | Expression data reported |
|---|---|---|
| Chinese white pear | 15, 36, 80, 110, 145, and 167 days after flowering | RPKM; Table 4 |
| Apple | Young, expanding, and mature fruit; Xifuhaitang and Golden Delicious | TPM; Table 5 |
| Peach | 41, 54, 69, 83, 111, and 125 days after flowering | `GSE71561`; Table 6 reports TPM, while the Discussion describes microarray data |
- Examine candidate-gene expression profiles across developmental stages within each species.
- Compare expression patterns among candidate genes within each dataset.
- Explore possible associations with fruit development and lignification.
The paper also describes apple tissue collection, RNA extraction, and library preparation as part of the original study.
**Note:** The peach platform/unit inconsistency remains unresolved. These datasets do not represent a uniform RNA-seq experiment, and absolute expression values should not be directly compared across species.


### Proposed modern workflow
```text
       Retrieve developmental expression data
                         ↓
       Verify platform, metadata and gene IDs
                         ↓
              Identify the data type
                         │
      ┌──────────────────┼──────────────────┐
      ↓                  ↓                  ↓
  Raw RNA-seq        Microarray       Published summaries
      ↓                  ↓                  │
  Mapping or         Platform-specific      │
  quantification     preprocessing          │
      ↓                  ↓                  │
  Paralog-level      Probe-to-gene          │
  assignment check   mapping check          │
      │                  │                  │
      └──────────────────┴──────────────────┘
                         ↓
          Extract candidate-gene expression
                         ↓
           Visualize developmental profiles
                         ↓
         Statistical testing if supported
             by the experimental design
                         ↓
              Biological interpretation
```
#### Verify expression data and sample information
- Confirm the original data sources, particularly the peach dataset (`GSE71561`).
- Resolve the ambiguity involving merged apple gene IDs in Table 5.
- Check tissue, developmental stage, genotype, sequencing platform, biological replicates, batch, and gene IDs.
- Keep datasets from different species and studies separate.

#### Select an analysis approach according to the data type
| Available data | Analysis approach |
|---|---|
| Raw RNA-seq data | Read mapping or transcript quantification, followed by expression analysis |
| Microarray data | Platform-specific preprocessing and probe-to-gene mapping |
| Published expression summaries | Descriptive analysis and visualization within each study |
**RNA-seq:**
- Check whether reads can be assigned reliably to individual paralogs.
- For count-based differential expression analysis, use appropriate count data, biological replicates, and an experimental design.
- Do not use TPM or RPKM values directly as raw counts.
**Microarray:**
- Check the platform, probe annotation, and preprocessing methods.
- Determine whether probes can distinguish closely related paralogs or isoforms.
**Published expression summaries:**
- Describe expression patterns without reconstructing unavailable replicate-level data or statistical tests.
#### Visualize developmental expression profiles
- Plot candidate-gene expression across developmental stages within each dataset.
- Compare expression patterns rather than absolute expression values across unrelated studies.
- For cross-species comparisons, establish comparable orthologs and sampling conditions first.
The analysis commands depend on the available data and experimental design.



## Proposed final review
Summarize the evidence for each candidate gene:
- Original gene and protein IDs.
- Sequence similarity and conserved domains.
- Phylogenetic position and branch support.
- Motif patterns.
- Selection analysis.
- Collinear relationships.
- Developmental expression profiles.

Distinguish observed results, supported biological interpretations, and hypotheses requiring further investigation.


## Reported findings (2021)
- The study lists 35 candidate protein entries: 8 pear, 12 apple, and 15 peach entries. The later claim of 22 genes remains unresolved (see below).
- The phylogenetic analysis separates the sequences into two main groups, with differences in motif composition.
- Twelve family-associated collinear pairs were reported across the pairwise species comparisons.
- Candidate genes show different developmental expression profiles. For example, pear `Pbr034039.1` has its highest reported expression at 36 days after flowering (Table 4).
The paper discusses possible connections with lignification and fruit development. These findings identify candidates for further investigation but do not establish causal biological functions.

## Source limitations
The following points require further verification against the original data or analysis outputs.
- **Protein entries versus gene loci:** The Abstract reports 35 genes, while the Results describes 35 predicted proteins and later reports 22 genes after considering splice variants (pp. 184, 186). Table 1 groups some distinct apple IDs with non-overlapping coordinates under shared custom labels (p. 187).
- **Selection statistics:** The reported significance of M0/M3 comparisons is inconsistent with some values in Table 2. The M7/M8 column and its footnote also require clarification. The Discussion refers to four groups rather than the five listed in Table 2 (pp. 187, 190, 192).
- **Expression provenance:** Peach expression values are labelled TPM in Table 6, while the Discussion describes microarray data (p. 193). Apple Table 5 also combines multiple IDs in one row (p. 192).
- **Reproducibility:** Complete command lines, software environments, alignments, model-control files, and database release information are not available in the article.
No original numerical results have been changed in this README.


## Current development status
| Component | Status |
|---|---|
| Original study | Published in 2021 |
| Original workflow documentation | Based on the published paper |
| Proposed modern workflow | Drafted |
| Python helper and BLAST search/extraction | Previously tested on small synthetic protein datasets |
| Modern reanalysis using the original study datasets | Not yet run |

The proposed workflow was initially prepared on 2026-12-10 and revised on 2026-12-15 for readability and learning purposes.

Limited Python helper and BLAST checks were performed on synthetic protein data in the earlier version. These checks evaluated file handling, ID mapping, and command execution, not biological results. Bash syntax was checked in the learning-style revision, but execution tests were not repeated.

The other modern analysis modules remain untested. No end-to-end reproduction or new biological results are claimed.




## References
### Original study
Li, L., Tao, S., Zhang, H., Huang, W., Dunwell, J. M., and Li, M. (2021). Identification and Characterization of the CCoAOMT Gene Family in Apple, Chinese White Pear, and Peach. *J. Amer. Soc. Hort. Sci.*, **146**(3), 184–195. [DOI](https://doi.org/10.21273/JASHS04950-20).

### Software and methods
| Software | Reference |
|---|---|
| BLAST+ | Camacho et al. (2009). [DOI](https://doi.org/10.1186/1471-2105-10-421) |
| HMMER | Eddy (2011). [DOI](https://doi.org/10.1371/journal.pcbi.1002195) |
| MEGA5 | Tamura et al. (2011). [DOI](https://doi.org/10.1093/molbev/msr121) |
| PhyML 3.0 | Guindon et al. (2010). [DOI](https://doi.org/10.1093/sysbio/syq010) |
| MAFFT | Katoh and Standley (2013). [DOI](https://doi.org/10.1093/molbev/mst010) |
| IQ-TREE 2 | Minh et al. (2020). [DOI](https://doi.org/10.1093/molbev/msaa015) |
| MEME Suite | Bailey et al. (2009). [DOI](https://doi.org/10.1093/nar/gkp335) |
| CLUSTAL W | Thompson et al. (1994). [DOI](https://doi.org/10.1093/nar/22.22.4673) |
| PAL2NAL | Suyama et al. (2006). [DOI](https://doi.org/10.1093/nar/gkl315) |
| PAML | Yang (2007). [DOI](https://doi.org/10.1093/molbev/msm088) |
| MCScanX | Wang et al. (2012). [DOI](https://doi.org/10.1093/nar/gkr1293) |