"""Translate project-relative source addresses recorded before directories were renamed."""


def current_source_path(recorded):
    head, separator, tail = str(recorded).replace("\\", "/").partition("/")
    folders = {"ODRP修正_20261104": "PharmState-Research", "LumenAtlas": "PharmState Atlas"}
    return folders.get(head, head) + separator + tail
