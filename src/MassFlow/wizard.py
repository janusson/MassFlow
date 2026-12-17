import logging
from pathlib import Path

import yaml
from rich.console import Console
from rich.prompt import Confirm, FloatPrompt, IntPrompt, Prompt

console = Console()
logger = logging.getLogger(__name__)


def run_config_wizard(output_path: Path) -> None:
    """
    Interactively guides the user through creating a MassFlow configuration file.

    The wizard prompts for the most critical settings and saves them to the
    specified YAML file.
    """
    console.print(
        "\n[bold cyan]Welcome to the MassFlow Configuration Wizard![/bold cyan]"
    )
    console.print(
        "This tool will help you create a configuration file for your annotation project.\n"
    )

    # 1. Project Settings
    console.print("[bold yellow]--- Project Settings ---[/bold yellow]")
    project_name = Prompt.ask("Project name", default="MassFlow_Project")
    output_dir = Prompt.ask("Output directory", default="results")

    # 2. Input Settings
    console.print("\n[bold yellow]--- Input Settings ---[/bold yellow]")
    input_path = Prompt.ask("Path to your experimental spectra (file or directory)")
    library_path = Prompt.ask("Path to your reference library (.msp, .db, etc.)")

    console.print("Choose a storage backend:")
    console.print("  - [bold]sqlite[/bold]: Standard, compatible (Default)")
    console.print(
        "  - [bold]hybrid[/bold] / [bold]zarr[/bold]: experimental storage "
        "backends, outside the qualified release"
    )
    storage_backend = Prompt.ask(
        "Backend", choices=["sqlite", "hybrid", "zarr"], default="sqlite"
    )

    # 3. Processing Settings
    console.print("\n[bold yellow]--- Processing Settings ---[/bold yellow]")
    # Each filter is applied only when the user explicitly enables it, so a
    # value typed here is never silently inert (or silently applied).
    filter_min_peaks = Confirm.ask(
        "Drop spectra with fewer than a minimum number of fragment peaks?",
        default=False,
    )
    min_peaks = (
        IntPrompt.ask("Minimum fragment peaks per spectrum", default=5)
        if filter_min_peaks
        else None
    )
    console.print(
        "Absolute intensity filtering removes peaks below a threshold in your "
        "data's own intensity units (libraries scaled to a maximum of 999 or 100 "
        "lose every peak at 1000). It is off by default."
    )
    filter_by_intensity = Confirm.ask(
        "Enable absolute intensity filtering?", default=False
    )
    noise_threshold = (
        FloatPrompt.ask(
            "Absolute intensity threshold (peaks below it are dropped)",
            default=1000.0,
        )
        if filter_by_intensity
        else None
    )

    # 4. Similarity Settings
    console.print("\n[bold yellow]--- Similarity Settings ---[/bold yellow]")
    console.print("Choose a similarity algorithm:")
    console.print(
        "  - [bold]modified_cosine[/bold]: precursor-shifted (analogue) search "
        "(default); returns many more candidates, including for compounds "
        "absent from the library"
    )
    console.print(
        "  - [bold]cosine[/bold]: precursor-windowed spectral match (the "
        "qualified 0.1.0a1 ranking path)"
    )
    console.print(
        "  - [bold]spectral_entropy[/bold]: Li et al. entropy similarity, "
        "weighted by default; candidate domain follows the cosine identity "
        "window unless search_domain is set in the configuration"
    )
    console.print(
        "  - spec2vec, ms2deepscore, consensus, cascade: experimental, outside "
        "the qualified release"
    )
    algorithm = Prompt.ask(
        "Algorithm",
        choices=[
            "cosine",
            "modified_cosine",
            "spectral_entropy",
            "spec2vec",
            "ms2deepscore",
            "consensus",
            "cascade",
        ],
        default="modified_cosine",
    )

    console.print(
        "MassFlow's target-decoy q-values are uncalibrated diagnostics, not "
        "validated FDR control. The cutoff is applied only when decoys compete; "
        "otherwise candidates are kept and marked uncalibrated."
    )
    fdr_threshold = FloatPrompt.ask(
        "Uncalibrated target-decoy q-value cutoff (fdr_threshold)", default=0.01
    )
    ms1_tol = FloatPrompt.ask("MS1 precursor tolerance (Da)", default=0.02)

    # 5. Export Settings
    console.print("\n[bold yellow]--- Export Settings ---[/bold yellow]")
    console.print(
        "CSV is the supported export; 'mztab' writes an experimental, "
        "non-conformant mzTab-shaped table."
    )
    export_format = Prompt.ask("Export format", choices=["csv", "mztab"], default="csv")

    # Construct the config dict
    config_dict = {
        "project": {
            "name": project_name,
            "output_directory": output_dir,
        },
        "input": {
            "input_path": input_path,
            "library_path": library_path,
            "storage_backend": storage_backend,
        },
        "processing": {
            "filter_min_peaks": filter_min_peaks,
            **({"min_peaks": min_peaks} if min_peaks is not None else {}),
            "filter_by_intensity": filter_by_intensity,
            **(
                {"noise_threshold": noise_threshold}
                if noise_threshold is not None
                else {}
            ),
        },
        "similarity": {
            "algorithm": algorithm,
            "fdr_threshold": fdr_threshold,
            "ms1_tolerance": ms1_tol,
        },
        "export": {
            "format": export_format,
        },
    }

    # Save to YAML
    try:
        with open(output_path, "w") as f:
            yaml.dump(config_dict, f, default_flow_style=False, sort_keys=False)

        console.print(
            f"\n[bold green]✓ Configuration successfully saved to {output_path}[/bold green]\n"
        )
    except Exception as e:
        console.print(f"\n[bold red]Error saving configuration: {e}[/bold red]")
        raise
