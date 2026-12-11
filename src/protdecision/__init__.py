"""ProtDecision — assay-conditioned, residue-grounded multimodal protein reasoning.

Public entry points live in the sub-packages:
    encoders/  frozen sequence pLM + residue-level 3D encoder
    fusion/    residue fusion, global/local protein tokens, LLM projector
    models/    ProtDecision model + matched non-LLM baseline (B5)
    losses/    ranking / residue / consistency objectives
    datasets/  alignment, grounding, DMS record datasets + counterfactuals
    eval/      ranking + grounding metrics, interventions, subgroups, stats
"""

__version__ = "0.1.0"

__all__ = ["__version__"]
