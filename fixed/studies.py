"""Study selection shared by the combined verifier and the figure renderer."""

from pathlib import Path

TOPICS = {"size": "fixed", "topology": "invisible", "time": "sampling"}


def selected(topic=None):
    """Only a packaged subset carries the explicit STUDY file.

    A missing manuscript in a full checkout must never silently reduce coverage.
    """
    if topic is not None and topic not in TOPICS:
        raise ValueError("Unknown topic")
    marker = Path(__file__).with_name("STUDY")
    if marker.is_file():
        name = marker.read_text(encoding="utf-8").strip()
        if name not in TOPICS or topic not in (None, name):
            raise ValueError(f"Topic unavailable in this bundle ({name})")
        return name
    return topic
