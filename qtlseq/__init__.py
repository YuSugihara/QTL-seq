"""QTL-seq v3: high-performance bulked segregant analysis pipeline and library API."""

__version__ = "3.0.0"

from qtlseq.annotate import VariantAnnotator
from qtlseq.index import VariantFilter
from qtlseq.pipeline import PipelineConfig, PlotConfig, run_full_pipeline, run_plot_pipeline
from qtlseq.qc import collect_bam_metrics, collect_fastq_metrics, diagnose_parameters

__all__ = [
    "__version__",
    "PipelineConfig",
    "PlotConfig",
    "run_full_pipeline",
    "run_plot_pipeline",
    "VariantAnnotator",
    "VariantFilter",
    "collect_fastq_metrics",
    "collect_bam_metrics",
    "diagnose_parameters",
]
