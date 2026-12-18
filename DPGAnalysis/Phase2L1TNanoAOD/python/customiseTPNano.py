"""Add TP/board input tables to the NanoAOD"""
import FWCore.ParameterSet.Config as cms


def _add_tables(process, task_name, path, extra, fragment="tpNanotables_cff"):
    """Add the tables; optionally add "extra" columns.

    Repeated calls share the same modules, so you only add extra columns once.
    extra=False does not remove columns already added by an earlier call.
    Create and schedule the named path if absent.
    """
    if not hasattr(process, task_name):
        process.load('DPGAnalysis.Phase2L1TNanoAOD.' + fragment)
    task = getattr(process, task_name)
    if extra:
        from DPGAnalysis.Phase2L1TNanoAOD.extraTPVariables_cff import extraTPVariables
        for label, extra_variables in extraTPVariables.items():
            if label in task.moduleNames():
                variables = getattr(process, label).variables
                for name, variable in extra_variables.parameters_().items():
                    if not hasattr(variables, name):
                        setattr(variables, name, variable.clone())
    if not hasattr(process, path):
        setattr(process, path, cms.Path())
        if process.schedule is not None:
            process.schedule.append(getattr(process, path))
    getattr(process, path).associate(task)
    return process


def add_tp_tables(process, *, path='nanoAOD_step', extra=False):
    """Attach external L1T inputs: ECAL, HCAL/HF, tracks and HGCal."""
    return _add_tables(process, 'tpTablesTask', path, extra)


def add_ctl1_input_tables(process, *, path='nanoAOD_step', extra=False):
    """Attach native CTL1 board-source tables; GCT uses actual TM18 payloads."""
    return _add_tables(process, 'ctl1BoardInputsTask', path, extra, 'ctl1Tables_cff')


def add_ctl1_pf_input_tables(process, *, path='nanoAOD_step', extra=False):
    """Attach processed calo/tracks plus shared GMT muons and GTT vertices."""
    return _add_tables(process, 'ctl1PFInputTablesTask', path, extra, 'ctl1Tables_cff')


def add_gtt_input_tables(process, *, path='nanoAOD_step', extra=False):
    """Reuse the canonical track table for GTT inputs."""
    return _add_tables(process, 'gttInputsTask', path, extra, 'gttTables_cff')


def add_stored_fall26_tables(process, *, path='nanoAOD_step', extra=False):
    """Extract the audited old-format file without rerunning L1."""
    return _add_tables(process, 'storedTPsTask', path, extra, 'storedFall26Tables_cff')


def add_stored_fall26_correlator_tables(process, *, path='nanoAOD_step', extra=False):
    """Extract historical emulator source views, not complete board inputs."""
    return _add_tables(process, 'storedCorrelatorSourcesTask', path, extra, 'storedFall26Tables_cff')


def add_ctl1_pf_candidate_tables(process, *, path='nanoAOD_step', extra=False):
    """Attach internal PF candidates from the four CTL1 regional producers."""
    return _add_tables(process, 'ctl1PFCandidateTablesTask', path, extra, 'ctl1Tables_cff')


def add_ctl1_puppi_tables(process, *, path='nanoAOD_step', extra=False):
    """Attach PUPPI output candidates from the four CTL1 regional producers."""
    return _add_tables(process, 'ctl1PuppiOutputTablesTask', path, extra, 'ctl1Tables_cff')


def add_ctl1_tables(process, *, path='nanoAOD_step', extra=False):
    """Attach CTL1 board inputs, PF inputs, PF candidates and PUPPI outputs."""
    process = add_ctl1_input_tables(process, path=path, extra=extra)
    process = add_ctl1_pf_input_tables(process, path=path, extra=extra)
    process = add_ctl1_pf_candidate_tables(process, path=path, extra=extra)
    return add_ctl1_puppi_tables(process, path=path, extra=extra)
