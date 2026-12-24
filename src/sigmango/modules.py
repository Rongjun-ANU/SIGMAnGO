"""Public module selectors and the corresponding historical product names."""

CURRENT_NAMES = {"gas": "nebular", "ewha": "ew"}
ARCHIVE_NAMES = {current: old for old, current in CURRENT_NAMES.items()}


def canonical_module(name: str) -> str:
    """Accept earlier selectors while planning only current products."""
    return CURRENT_NAMES.get(name, name)


def archive_family(name: str) -> str:
    """Use the original family when looking up archive layouts and evidence."""
    return ARCHIVE_NAMES.get(name, name)


def nebular_settings(record):
    """Read the stored settings without modifying a fingerprinted record."""
    settings = record["settings"]
    names = settings.keys() & {"nebular", "gas"}
    if len(names) != 1:
        raise ValueError("Missing or ambiguous nebular module settings")
    name, = names
    return settings[name]
