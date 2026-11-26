# 16S rRNA phylogeny of endophytic bacteria from rubber tree (*Hevea brasiliensis*)

Code used for the 16S rRNA gene phylogeny in the manuscript "Endophytic *Bacillus* spp. isolates for the biological control of *Meloidogyne javanica* and the promotion of soybean growth" (in preparation for *Journal of Phytopathology*): identification of 63 endophytic bacteria isolated from rubber tree in the Brazilian Amazon, against 79 type strains.

The 16S rRNA gene sequences of the isolates are deposited in GenBank under accession numbers [XXXXXXXX–XXXXXXXX].

## Repository layout

| Folder | Contents |
| --- | --- |
| `essential/` | Custom scripts written for this study. Every number and figure in the phylogeny section of the paper comes from them. |
| `supplementary/` | Calls to third-party programs (BLAST, MAFFT, trimAl, barrnap, IQ-TREE) and software versions. See `supplementary/COMMANDS.md`. |

## Workflow

| Step | What | Where |
| --- | --- | --- |
| 1 | Consensus sequences from the forward and reverse Sanger reads (.ab1) of each isolate | `essential/1_sanger_consensus/build_consensus_16S.py` |
| 2 | Check of the consensus sequences against high-quality bases and independent sequencing runs | `essential/1_sanger_consensus/validate_consensus_16S.py` |
| 3 | 16S rRNA gene of isolate 204B16R-AC from its complete genome: barrnap, then majority-rule consensus of the 9 copies | `supplementary/COMMANDS.md` (barrnap) and `essential/2_genome_16S_isolate204/genome_16S_consensus.py` |
| 4 | Selection of reference type strains (BLASTn) | `supplementary/COMMANDS.md` |
| 5 | Multiple alignment (MAFFT L-INS-i) | `supplementary/COMMANDS.md` |
| 6 | Alignment trimming (trimAl) | `supplementary/commands/trim_alignment.sh` |
| 7 | Maximum-likelihood tree, SH-aLRT and bootstrap (IQ-TREE) | `supplementary/commands/iqtree_16S.pbs` and `supplementary/COMMANDS.md` |
| 8 | Alignment statistics and sequence identity of each isolate with the closest type strain(s) (Supplementary Table S1) | `essential/3_identity/identity_16S.py` |
| 9 | Figure 1 (whole tree) and Supplementary Figure S1 (expanded clades) | `essential/4_figures/` |

## Usage

All scripts require Python 3 and Biopython; the figure scripts also require matplotlib. Each script describes its method and options at the top of the file (`python <script>.py -h` for the ones with options).

```bash
# 1-2. Sanger consensus (input: one folder per isolate, each with the 27F and 1492R .ab1 reads)
python essential/1_sanger_consensus/build_consensus_16S.py <reads_folder> <output_folder>
python essential/1_sanger_consensus/validate_consensus_16S.py <reads_folder> <all_runs_folder> <output_folder>

# 3. 16S of isolate 204B16R-AC from the 9 copies extracted from the genome
python essential/2_genome_16S_isolate204/genome_16S_consensus.py 204_16S_genoma_9copias.fasta \
    --name 204_204B16R_AC --output 204_16S_genome_consensus.fasta

# 8. Identity with the closest type strains + alignment statistics
python essential/3_identity/identity_16S.py \
    alinhamento_16S_143_mafft_aparadofinal.fasta arvore_16S_normal.treefile \
    --outgroup Thermotoga_maritima_MSB8_T_M21774.1

# 9. Figures (PDF, SVG and 600-dpi JPG, in English and Portuguese)
python essential/4_figures/tree_figure_full.py arvore_16S_normal.treefile figures/
python essential/4_figures/tree_figure_clades.py arvore_16S_normal.treefile figures/
```

File names such as `alinhamento_16S_143_mafft_aparadofinal.fasta` and `arvore_16S_normal.treefile` are the names of the data files used in the study. Sequence names expected by the scripts: isolates `ISO_<number>_<code>` (e.g. `ISO_7_7B6C_AM`); type strains `Genus_species_<strain>_T_<accession>` (e.g. `Bacillus_subtilis_IAM_12118_T_NR_112116.2`).

## Software versions

| Software | Version |
| --- | --- |
| MAFFT | 7.505 |
| trimAl | 1.5.0 |
| IQ-TREE | 2.3.5 |
| hifiasm | 0.25.0 |
| barrnap | 0.9 |
| Python | 3.13 |
| Biopython | 1.88 |
| matplotlib | 3.11 |

## License

MIT License (see `LICENSE`).
