"""
rebveal: robust EBV enrichment and latency calling in single-cell RNA-seq.

rebveal identifies latently and lytically EBV-infected cells in droplet-based
scRNA-seq data by modeling per-sample ambient viral RNA contamination and
testing each cell's viral gene expression pattern against this ambient null.

Core features:
    - Ambient-aware Poisson GLM modeling of viral UMI depth
    - Adaptive per-sample viral-fraction threshold selection
    - Pattern-sensitive Poisson-deviance decomposition test over latency genes
    - FDR-controlled calling with non-B cell false-positive validation
    - Latency program classification (Lat I/II/III/Lytic)
    - Canonical GT-AG splice junction confidence annotation

Typical usage (command line):
    rebveal extract sample1 --r1 raw_R1.fq.gz --r2 raw_R2.fq.gz --out-dir extracted/
    rebveal align --r1 extracted/sample1_R1.fq.gz --r2 extracted/sample1_cdna.fq.gz \\
                  --star-index ebv_index/ --whitelist 3M-5pgex-jan-2023.txt \\
                  --out-dir star_out/
    rebveal build-pickle --cohort-dir star_out/ --out cell_genes.pkl
    rebveal call --config config.yaml --out-dir results/

See docs/pipeline.md for end-to-end examples.
"""

from rebveal._version import __version__
from rebveal.provenance import ProvenanceError, load_summary, require_provenance

__all__ = [
    "ProvenanceError",
    "__version__",
    "load_summary",
    "require_provenance",
]
