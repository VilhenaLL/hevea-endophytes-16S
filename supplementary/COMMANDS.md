# Third-party programs: commands and versions

These steps use published programs, not custom code. They are recorded here so that the analysis can be repeated exactly.

## Software versions

| Software | Version | Used for |
| --- | --- | --- |
| BLASTn (NCBI web) | — | Selection of reference type strains |
| hifiasm | 0.25.0 | Genome assembly of isolate 204B16R-AC (PacBio HiFi) |
| barrnap | 0.9 | rRNA genes in the genome of isolate 204B16R-AC |
| MAFFT | 7.505 | Multiple alignment |
| trimAl | 1.5.0 (compiled from github.com/inab/trimal, tag v1.5.0) | Alignment trimming |
| IQ-TREE | 2.3.5 (multicore, Linux x86 64-bit) | Model selection, ML tree, SH-aLRT and bootstrap |
| Python / Biopython / matplotlib | 3.13 / 1.88 / 3.11 | Custom scripts (`essential/`) |

## 1. Selection of reference type strains (BLASTn)

Each isolate consensus was searched with BLASTn (NCBI web) against the database *16S ribosomal RNA sequences (Bacteria and Archaea)* (type strains only). The type strains of the 5 closest species of each isolate were kept (74 type strains), plus the type species of 5 genera (*Pseudomonas aeruginosa*, *Tsukamurella paurometabola*, *Achromobacter xylosoxidans*, *Enterobacter cloacae* and *Lelliottia nimipressuralis*), for 79 type strains in total. *Thermotoga maritima* MSB8 (M21774.1) was added as the outgroup.

One record was removed after checking: the two NCBI records labelled as *Calidifontibacillus erzurumensis* type strain P2 (NR_178988.1 and NR_180225.1) come from other strains and are 99.9% identical to *B. subtilis*; the true type strain (MG777517.1) is very different and was not among the 5 closest species of any isolate.

## 2. 16S rRNA gene of isolate 204B16R-AC from its complete genome (barrnap)

Genome: PacBio HiFi, assembled with hifiasm 0.25.0 into a single circular contig (`ptg000001c`, 3,942,023 bp).

```bash
barrnap --kingdom bac bac204_hifiasm.fasta > bac204_rrna.gff
```

barrnap found 9 complete *rrn* operons (16S-23S-5S), 8 on the + strand and 1 on the − strand. The 9 copies of the 16S rRNA gene (1,548 bp each, no indels between them) were extracted with the GFF coordinates, in the gene orientation, into `204_16S_genoma_9copias.fasta`. The majority-rule consensus used in the phylogeny was then made with `essential/2_genome_16S_isolate204/genome_16S_consensus.py` (9 variable sites; the consensus is identical to one of the real copies).

## 3. Multiple alignment (MAFFT L-INS-i)

Input: 63 isolate consensus sequences + 79 type strains + outgroup (143 sequences).

```bash
mafft --localpair --maxiterate 1000 --adjustdirection --thread -1 \
      entrada_alinhamento_143.fasta > alinhamento_16S_143_mafft.fasta
```

No sequence needed to be reverse-complemented. Result: 1,658 columns.

## 4. Alignment trimming (trimAl)

Script: `commands/trim_alignment.sh`. Two steps:

```bash
# ends: keep the columns between the first and the last column with a base in >= 95% of the sequences (columns 130-1551)
trimal -in alinhamento_16S_143_mafft.fasta -out alinhamento_16S_143_mafft_ends.fasta \
       -selectcols { 0-128,1551-1657 }
# internal gappy columns
trimal -in alinhamento_16S_143_mafft_ends.fasta -out alinhamento_16S_143_mafft_trimmed.fasta \
       -gappyout -colnumbering
```

Result: 1,658 → 1,422 → 1,342 positions (647 variable, 565 parsimony-informative). The trimmed alignment was then saved as `alinhamento_16S_143_mafft_aparadofinal.fasta`, the input of IQ-TREE.

## 5. Maximum-likelihood tree (IQ-TREE)

Command recorded in the IQ-TREE log of the run used in the paper (`arvore_16S_normal.log`):

```bash
iqtree2 -s alinhamento_16S_143_mafft_aparadofinal.fasta -m MFP --runs 10 -b 1000 -alrt 1000 \
        -o Thermotoga_maritima_MSB8_T_M21774.1 -T 16 --seed 20261002 --prefix arvore_16S_normal
```

- `-m MFP`: ModelFinder, BIC; selected model TIM3+F+I+R3.
- `--runs 10`: 10 independent tree searches; the one with the highest likelihood is kept (log-likelihood −10516.47).
- `-b 1000 -alrt 1000`: 1,000 non-parametric bootstrap replicates and 1,000 SH-aLRT replicates.
- `-o`: outgroup used to root the tree.

The job script for the PBS cluster is in `commands/iqtree_16S.pbs` (cluster paths and e-mail replaced by placeholders), with the same command as the log.
