"""
Protocol definitions for the Drug Response Prediction Subnet.

This module defines the communication protocols between validators and miners
for drug response prediction tasks using synthetic genomic data.
"""

from typing import Dict, Any, Optional

import bittensor as bt

from niome_subnet.genomics.model import Task

class GenomicsTaskSynapse(bt.Synapse):
    """Protocol for genomics simulation tasks."""

    # Input fields
    task: Optional[Task] = None
    timeout: Optional[float] = None  # Timeout window for submission

    # Output fields
    vcf_content: Optional[str] = None
    elapsed_time: Optional[float] = None
    answer_json: Optional[Dict[str, Any]] = None  # Structured answer JSON
    signature: Optional[str] = None  # Cryptographic signature
    error: Optional[str] = None  # Set when miner forward fails validation / IO

    def deserialize(self) -> bt.Synapse:
        """Deserialize the GenomicsTaskSynapse Object."""
        return self