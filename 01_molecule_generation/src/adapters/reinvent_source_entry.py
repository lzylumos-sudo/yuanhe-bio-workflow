"""SUDO child entry point: resolve REINVENT Python modules from one chosen tree."""
import argparse
import importlib.abc
import importlib.util
import importlib.machinery
import json
import sys
from pathlib import Path

class SourceTree(importlib.abc.MetaPathFinder):
    def __init__(self, directory):
        self.directory = directory.resolve()
        self.loaded = {}
    def find_spec(self, name, path=None, target=None):
        parts = name.split(".")
        if parts[0] not in ("reinvent", "reinvent_plugins"):
            return None
        if any(not part.isidentifier() for part in parts):
            raise ImportError("Invalid REINVENT module name")
        node = self.directory.joinpath(*parts)
        if not node.resolve().is_relative_to(self.directory):
            raise ImportError("REINVENT package points outside selected source")
        package = node / "__init__.py"
        module = node.with_suffix(".py")
        file = package if package.is_file() else module if module.is_file() else None
        if file:
            actual = file.resolve()
            if not actual.is_relative_to(self.directory):
                raise ImportError("REINVENT module points outside selected source")
            self.loaded[name] = str(actual)
            return importlib.util.spec_from_file_location(name, actual,
                submodule_search_locations=[str(node)] if file == package else None)
        if node.is_dir():
            self.loaded[name] = str(node.resolve())
            spec = importlib.machinery.ModuleSpec(name, loader=None, is_package=True)
            spec.submodule_search_locations = [str(node.resolve())]
            return spec
        raise ImportError("Module missing from selected REINVENT tree: " + name)

def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--audit", required=True, type=Path)
    parser.add_argument("cli", nargs=argparse.REMAINDER)
    args = parser.parse_args(argv)
    if any(n.split(".")[0] in ("reinvent","reinvent_plugins") for n in sys.modules):
        raise RuntimeError("REINVENT already imported before source selection")
    resolver = SourceTree(args.source)
    sys.meta_path.insert(0, resolver)
    sys.argv = ["reinvent"] + (args.cli[1:] if args.cli[:1] == ["--"] else args.cli)
    try:
        from reinvent.Reinvent import main_script
        return main_script()
    finally:
        args.audit.write_text(json.dumps({"source":str(resolver.directory),
            "python":sys.executable,"imports":resolver.loaded,
            "meaning":"Import source evidence only; execution may have failed."}, indent=2)+"\n")

if __name__ == "__main__":
    raise SystemExit(main())
