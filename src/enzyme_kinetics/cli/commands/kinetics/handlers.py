from enzyme_kinetics.cli.commands.kinetics.arguments import KineticArgs
from enzyme_kinetics.cli.results import CommandResult


def handle_kinetics(command: KineticArgs) -> CommandResult:
    """Fit kinetic models to each HPLC peak and write results and plots to a directory.

    Reads a PeakAnalyzer CSV of assay data from PATH and writes a kinetic
    constants CSV and diagnostic plots to TARGET_DIR. Pass --calibration-path
    with a standards CSV to report kcat and kcat/Km in physical units.
    """
    from enzyme_kinetics.analysis.pipeline import run_enzyme_kinetic_analysis_pipeline
    from enzyme_kinetics.io import CleaningOptions, read_clean_csv

    frame = read_clean_csv(
        command.source,
        options=CleaningOptions(snake_case=True, drop_indexlike=True),
    )

    result = run_enzyme_kinetic_analysis_pipeline(frame, **command.to_kwargs())

    return CommandResult(outputs=result)


HANDLERS = {
    KineticArgs: handle_kinetics,
}
