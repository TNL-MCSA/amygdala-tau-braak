# Regions of interest

All masks are binary MINC2 volumes (1 mm, 189 × 233 × 197) in the ADNI standard space used in the study. They contain no participant data.

## `braak_stages/`: tau-PET Braak stage ROIs

| File | Region | Voxels |
|---|---|---|
| `braak_stage1.mnc` | Braak I: transentorhinal cortex | 266 |
| `braak_stage2.mnc` | Braak II: entorhinal cortex + anterior CA1 | 1,659 |
| `braak_stage3.mnc` | Braak III: amygdala, perirhinal cortex, parahippocampal gyrus, anterior three-quarters of the fusiform gyrus | 6,639 |
| `braak_stage4.mnc` | Braak IV | 33,933 |
| `braak_stage5.mnc` | Braak V | 91,590 |
| `braak_stage6.mnc` | Braak VI | 15,260 |

The medial temporal ROIs follow Aumont et al. (2026, Neurobiology of Aging) and the CA1 definition Aumont et al. (2026, Eur J Nucl Med Mol Imaging); the other regions use the Desikan–Killiany–Tourville atlas, as in Pascoal et al. (2020, Brain). The lingual gyrus is not part of Braak III.

## `regions/`: regions used in the regional analyses

| File | Region | Source | Voxels |
|---|---|---|---|
| `amygdala_eroded.mnc` | Amygdala (DKT label, intensity-thresholded, eroded by 3 mm); identical to the amygdala part of `braak_stage3.mnc` | DKT | 803 |
| `ca1_anterior.mnc` | Anterior CA1; identical to the CA1 part of `braak_stage2.mnc` | Aumont et al. 2026, EJNMMI | 918 |
| `perirhinal_BA36.mnc` | Perirhinal cortex (Brodmann area 36) | ASHS-based probabilistic map, Aumont et al. 2026, Neurobiol Aging | 4,336 |
| `parahippocampal.mnc` | Parahippocampal cortex | ASHS-based probabilistic map, Aumont et al. 2026, Neurobiol Aging | 2,133 |
| `fusiform_anterior_without_BA36.mnc` | Anterior fusiform gyrus excluding Brodmann area 36 | DKT | 1,866 |
| `lingual.mnc` | Lingual gyrus (event-based model only) | DKT | 6,519 |

The cortical Braak ROIs exclude CSF-adjacent voxels with the intensity-based erosion described by Pascoal et al. (2020); the perirhinal and parahippocampal probabilistic maps were not eroded this way, so they are larger than their counterparts in `braak_stage3.mnc` (1,923 and 717 of their voxels fall inside `braak_stage3.mnc`). The lingual gyrus is not part of Braak III; 5,108 of its voxels lie inside `braak_stage5.mnc`.

The entorhinal cortex has no separate mask: its SUVR is obtained as (1,659 × SUVR_BraakII − 918 × SUVR_CA1) / 741 (see `R/01_prepare.R`). The alternative staging of the paper moves the amygdala from Braak III to Braak II: Braak II + amygdala = `braak_stage2 ∪ amygdala_eroded`; Braak III without amygdala = `braak_stage3 \ amygdala_eroded`.

## `amygdala_subregions/`

| Subregion | FreeSurfer nuclei | Files | Probability threshold | Bilateral volume |
|---|---|---|---|---|
| Basal | basal, paralaminar | `amygdala_basal_left.mnc`, `amygdala_basal_right.mnc` | 0.85 | 375 mm³ |
| Lateral | lateral | `amygdala_lateral_left.mnc`, `amygdala_lateral_right.mnc` | 0.90 | 571 mm³ |
| Centro-medial | central, cortical, accessory basal, corticoamygdaloid transition area | `amygdala_centromedial_left.mnc`, `amygdala_centromedial_right.mnc` | 0.90 | 331 mm³ |

FreeSurfer amygdala nuclei segmentations registered to ADNI space were grouped into the three subregions, thresholded by probability, filtered with `regions/amygdala_eroded.mnc` and edited at their edges so that subregions are separated by ~3 mm of unlabelled tissue (see the Methods of the paper).

`tools/figure_amygdala_masks.py masks/amygdala_subregions out.tiff <template.mnc>` draws Fig. S1. The ADNI space template is not redistributed here.
