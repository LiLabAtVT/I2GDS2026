"""Knowledge-graph schema for bioinformatics tools and pipeline steps.

Two layers:
  * Extracted*  - what the LLM returns for ONE highlighted passage (used as the
                  structured-output schema in extract.py).
  * Provenance  - added by our code, never by the LLM: plan name, passage id and
                  the verbatim source text that supports the node/edge.
"""
import re
from typing import List, Literal

from pydantic import BaseModel, Field

NodeType = Literal["Tool", "Step", "Parameter", "DataFormat", "Database", "Approach", "Constraint"]
EdgeType = Literal[
    "PRECEDES", "USES", "REQUIRES_INPUT", "PRODUCES", "ALTERNATIVE_TO", "CHOSEN_OVER", "HAS_LIMITATION"
]

NODE_TYPES = {
    "Tool": "A named software package or program (e.g. DADA2, DESeq2, maSigPro, phyloseq).",
    "Step": "A pipeline stage or analysis operation (e.g. 'remove chimeras', 'assign taxonomy').",
    "Parameter": "A named setting or test variant of a tool/step (e.g. 'PacBio mode', 'likelihood ratio test').",
    "DataFormat": "A data type flowing between steps (e.g. 'ASV table', 'reads', 'null communities').",
    "Database": "A reference database (e.g. SILVA).",
    "Approach": "A named overall strategy in a plan (e.g. 'Approach A - ASV-based').",
    "Constraint": "A limitation, caveat or resource need (e.g. 'needs HPC', 'V3-V4 limits species names').",
}

EDGE_TYPES = {
    "PRECEDES": "Step -> Step: the source step runs before the target step.",
    "USES": "Approach -> Step/Tool, Step -> Tool/Database/Parameter, Tool -> Database/Parameter.",
    "REQUIRES_INPUT": "Step/Tool -> DataFormat it consumes.",
    "PRODUCES": "Step/Tool -> DataFormat it outputs.",
    "ALTERNATIVE_TO": "Tool<->Tool or Approach<->Approach that could replace each other.",
    "CHOSEN_OVER": "Approach/Tool -> Approach/Tool the plan explicitly rejected in its favour.",
    "HAS_LIMITATION": "Approach/Tool/Step -> Constraint.",
}

# Allowed (source types, target types) per edge type; violating edges are dropped in extract.py.
_TA = {"Tool", "Approach"}
EDGE_ENDPOINTS = {
    "PRECEDES": ({"Step"}, {"Step"}),
    "USES": ({"Approach", "Step", "Tool"}, {"Step", "Tool", "Database", "Parameter"}),
    "REQUIRES_INPUT": ({"Step", "Tool"}, {"DataFormat"}),
    "PRODUCES": ({"Step", "Tool"}, {"DataFormat"}),
    "ALTERNATIVE_TO": (_TA, _TA),
    "CHOSEN_OVER": (_TA, _TA),
    "HAS_LIMITATION": ({"Approach", "Tool", "Step"}, {"Constraint"}),
}

# Node types that must be literally grounded in the highlighted passage.
# Approach/Constraint may also be grounded in the full plan (needed for CHOSEN_OVER).
STRICT_TYPES = {"Tool", "Step", "Parameter", "DataFormat", "Database"}


class ExtractedNode(BaseModel):
    name: str = Field(description="Canonical short name, e.g. 'DADA2', 'remove chimeras'.")
    type: NodeType
    description: str = Field(description="One sentence, based only on the text.")
    evidence: str = Field(description="Exact quote (copied verbatim) that mentions this entity.")


class ExtractedEdge(BaseModel):
    source: str = Field(description="Name of the source node (must match a node name).")
    target: str = Field(description="Name of the target node (must match a node name).")
    type: EdgeType
    evidence: str = Field(description="Exact quote (copied verbatim) that supports this relation.")


class ExtractionResult(BaseModel):
    nodes: List[ExtractedNode]
    edges: List[ExtractedEdge]


class Provenance(BaseModel):
    plan: str            # e.g. "Shuang"
    passage_id: str      # e.g. "Shuang-1"
    source_text: str     # verbatim evidence quote
    from_highlight: bool  # False if the evidence came only from the full plan (context)


def normalize(name: str) -> str:
    """Key used to merge duplicates across plans: lowercase, alphanumerics only."""
    return re.sub(r"[^a-z0-9]+", "", name.lower())


def node_id(node_type: str, name: str) -> str:
    return f"{node_type}:{normalize(name)}"


def schema_prompt() -> str:
    lines = ["Node types:"] + [f"- {k}: {v}" for k, v in NODE_TYPES.items()]
    lines += ["Edge types:"] + [f"- {k}: {v}" for k, v in EDGE_TYPES.items()]
    return "\n".join(lines)


if __name__ == "__main__":
    print(schema_prompt())
