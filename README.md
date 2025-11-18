# OSC Genome Gap Filling Pipeline

Pipeline for filling scaffold gaps in the Hi-C scaffolded OSC genome using Oxford Nanopore Technologies (ONT) long-read data.

Part of the **Handler et al., 2025** publication:

**The Drosophila OSC Genome: A Resource for Studies of Transposon and piRNA Biology**

## Overview

This repository contains the workflow for closing gaps introduced during Hi-C scaffolding of the OSC genome. This pipeline leverages ONT long-read data to span and fill these gaps, improving assembly contiguity and completeness.

## Repository Structure

```
├── script-files/          # Core gap-filling scripts
└── finish-structure.sh    # Main submission script for gap filling
```

## Pipeline Components

### Gap Identification
Scripts for identifying and characterizing gaps in the Hi-C scaffolded assembly.

### Long-Read Mapping
Tools for mapping ONT long reads to gap-flanking regions to identify reads spanning gaps.

### Gap Filling
Assembly and polishing of gap-spanning sequences to generate high-quality gap fills.

### Validation
Quality control scripts to verify gap fills and assess improvement in assembly contiguity.

## Requirements

- Apptainer

## Usage

Run the main gap-filling pipeline using:

```bash
bash finish-structure.sh
```

Adjust parameters in the script files based on your long-read data characteristics and gap sizes.

## Output

The pipeline produces:
- Gap-filled genome assembly with improved contiguity
- Statistics on gaps filled and remaining
- Quality metrics for filled regions
- Comparison of assembly metrics before and after gap filling

## Related Resources

### Main Publication Repository
https://github.com/BrenneckeLab/Handler_2025-OSC-genome

### UCSC Genome Browser Hub
https://genome-euro.ucsc.edu/s/Brennecke%2DLab/OSC_r1.01_Handler_et.al._2025

## Citation

Please find the proper citation in https://github.com/BrenneckeLab/Handler_2025-OSC-genome


## Contact

For questions or additional information, please contact:
dominik.handler@imba.oeaw.ac.at

## License

MIT License
