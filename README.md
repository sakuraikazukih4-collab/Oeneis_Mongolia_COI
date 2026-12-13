# Oeneis_Mongolia_COI

Scripts and data to reproduce Table 2 and Supplementary material 5 of

> Sakurai K, et al. (in prep.) Specimen records, morphological documentation, and COI sequence data of Oeneis newly sampled in Mongolia (Lepidoptera, Nymphalidae, Satyrinae). ZooKeys.

Both are calculated from the COI alignment used for the phylogenetic analysis (Fig. 15;
Supplementary material 3): Kimura 2-parameter (K2P) distances with pairwise deletion,
calculated with MEGA-CC, in the 481-bp COI region corresponding to positions 1678–2158 of the
*Oeneis buddha* mitochondrial genome (NC_066987).

## Contents

```
data/
  Supplementary_material_2.xlsx              examined specimens (Supplementary material 2);
                                             Country and BIN are used for Table 2
  Supplementary_material_3_alignment.fasta   the 249 aligned sequences (481 bp) used for Fig. 15
script/
  1_supplementary5_distances.py              runs MEGA-CC and writes Supplementary material 5
  2_table2_coi_summary.py                    writes Table 2
  K2P_pairwise.mao                           MEGA analysis options (K2P, pairwise deletion)
run_all.sh                                   runs the two scripts in order
```

## Requirements

- Python 3.12.13 with openpyxl 3.1.5
- MEGA-CC 12.1.2, with the command `megacc` in the PATH

## Usage

```
bash run_all.sh
```

or, in this order:

```
python3 script/1_supplementary5_distances.py
python3 script/2_table2_coi_summary.py
```

The second script reads the distance matrix written by the first.

## Output

```
results/
  megacc/                      K2P.meg (distance matrix used by both scripts) and the MEGA-CC log
  Supplementary_material_5/    Supplementary_material_5.xlsx                 one row per taxon
                               Supplementary_material_5_data_dictionary.csv  column definitions
                               Supplementary_material_5_description.csv      title and explanation note
  Table_2/                     Table_2_COI_summary.xlsx
```

- Supplementary material 5: distances among all 249 sequences; nearest species are searched
  among the named *Oeneis* species only.
- Table 2: distances among the Mongolian sequences generated in this study only.

## License

Code: MIT License (see LICENSE). Data in `data/`: CC BY 4.0.