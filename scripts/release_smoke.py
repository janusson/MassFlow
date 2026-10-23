"""Exercise the public CLI from an installed distribution in an external directory."""

from __future__ import annotations

import importlib
import importlib.metadata as metadata
import json
import subprocess
import sys
from pathlib import Path


def main() -> None:
    """Inspect the actual graph and run the documented core user workflows."""
    import MassFlow

    version, profile = sys.argv[1:]
    assert metadata.version("massflow") == version
    assert MassFlow.__version__ == version
    assert "site-packages" in str(Path(MassFlow.__file__).resolve())
    inventory = {
        d.metadata["Name"].lower(): d.version for d in metadata.distributions()
    }
    # matchms requires RDKit transitively; never claim this is an RDKit-free install.
    assert "rdkit" in inventory
    optional = (
        "torch",
        "gensim",
        "spec2vec",
        "ms2deepscore",
        "hnswlib",
        "watchfiles",
        "textual",
    )
    if profile == "all":
        for name in optional:
            assert name in inventory, f"missing declared extra: {name}"
            importlib.import_module(name)
    else:
        assert not set(optional) & inventory.keys(), (
            "optional extras leaked into core install"
        )
    cli = Path(sys.executable).parent / "massflow"
    for arguments in (
        ["--help"],
        ["init", "--output", "init.yaml"],
        ["tutorial"],
        [
            "db",
            "build",
            "--input",
            "tutorial/tutorial_library.msp",
            "--output",
            "tutorial/qualification.db",
            "--config",
            "tutorial/tutorial_config.yaml",
            "--category",
            "qualification",
        ],
        ["db", "inspect", "tutorial/qualification.db"],
        ["annotate", "--config", "tutorial/tutorial_config.yaml"],
    ):
        subprocess.run([str(cli), *arguments], check=True)
    assert Path("init.yaml").is_file()
    assert Path("tutorial/qualification.db").is_file()
    assert list(Path("tutorial").rglob("*_results.csv"))
    Path("installed.json").write_text(
        json.dumps(
            {
                "version": version,
                "module": MassFlow.__file__,
                "profile": profile,
                "dependencies": inventory,
                "requires_dist": metadata.requires("massflow"),
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
