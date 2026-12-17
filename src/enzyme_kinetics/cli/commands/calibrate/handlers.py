from enzyme_kinetics.cli.commands.calibrate.arguments import CalibrationArgs
from enzyme_kinetics.cli.results import CommandResult


def handle_calibration(command: CalibrationArgs) -> CommandResult:
    """Fit per-peak HPLC calibration curves and write a report and plot for each peak.

    Reads a PeakAnalyzer CSV of calibration standards from PATH and writes a
    parameter report and diagnostic plot per peak alongside OUTFILE. Pass
    --no-pretty to write the parameters as JSON instead of a text report.
    """
    from enzyme_kinetics.calibration.pipeline import run_calibration_pipeline
    from enzyme_kinetics.io import CleaningOptions, read_clean_csv

    frame = read_clean_csv(
        command.source,
        options=CleaningOptions(snake_case=True, drop_indexlike=True),
    )

    result = run_calibration_pipeline(frame, **command.to_kwargs())

    return CommandResult(outputs=result)


HANDLERS = {
    CalibrationArgs: handle_calibration,
}
