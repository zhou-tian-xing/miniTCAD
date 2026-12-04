"""Lossless edits to the complete YAML document, using the frozen validator."""
from copy import deepcopy
from pathlib import Path

import yaml

import minitcad


class FormModel:
    def __init__(self, raw):
        config = minitcad.parse_config_dict(raw)
        self.raw = deepcopy(raw)
        self.config = config

    @classmethod
    def from_file(cls, path):
        return cls(yaml.safe_load(Path(path).read_text(encoding="utf-8")))

    def apply_changes(self, patches):
        candidate = deepcopy(self.raw)
        for path, value in patches.items():
            target = candidate
            for key in path[:-1]:
                if isinstance(target, dict):
                    target = target.setdefault(key, {})
                else:
                    target = target[key]
            target[path[-1]] = value
        return self.replace_advanced_yaml(yaml.safe_dump(candidate, sort_keys=False))

    def replace_advanced_yaml(self, text):
        candidate = yaml.safe_load(text)
        config = minitcad.parse_config_dict(candidate)
        self.raw, self.config = deepcopy(candidate), config
        return config

    def yaml_text(self):
        return yaml.safe_dump(self.raw, sort_keys=False, allow_unicode=True)

    def save(self, path):
        # Reload the canonical document: SI saves intentionally become cm.
        saved = minitcad.save_config(self.config, path)
        replacement = self.from_file(saved)
        self.raw, self.config = replacement.raw, replacement.config
        return saved
