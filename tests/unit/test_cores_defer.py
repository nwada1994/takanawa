"""The tables and the listing of a cycle are made while the card makes the next sum (docs/findings/gpu.md, "Using all the cores"):
`Refinement.run` hands them over (`gpu.set_idle`), the thread that waits for the card (`gpu.run_idle`, in `Rows.sums`) makes them, and
what is written comes in the order of the cycles, whatever happens.  A stand-in for the Refinement, whose cycles are scripted, checks the
order of the work, the place where an exception of the work is raised, and every way that a run stops."""

from types import SimpleNamespace

import pytest

from takanawa import cycle_tables, gpu, gpu_rows, native_rows, refine, single
from test_fork_blocks import refinement_of
from test_gpu_run import needs_cpu_kernel, run as run_job, same_res, steady
from test_gpu_solve import fake     # noqa: F401  (a fixture: the fake driver that makes the rows, the product and the solution)


class Scripted:
    """The part of a Refinement that `run` uses: `cycle` makes the next scripted cycle and leaves its tables job."""

    def __init__(self, log, steps, waits=True):
        self.log, self.steps, self.waits = log, list(steps), waits
        self.cycles, self.ls, self.single = [], SimpleNamespace(built_single=True), SimpleNamespace(reason=None)
        self._tables_job = None
        self._defer_tables = False

    def _anis_due(self, done):
        return False

    def apply_delayed_anis(self):
        self.log.append("anis")

    def cycle(self):
        number = len(self.cycles) + 1
        self.log.append("cycle %d starts" % number)
        step = self.steps.pop(0) if self.steps else None
        if step is not None and step.get("before"):
            raise step["before"]
        if self.waits:
            self.log.append("cycle %d waits for the card" % number)
            gpu.run_idle()
        cycle = SimpleNamespace(number=number, is_last=False)
        self.cycles.append(cycle)
        self._tables_job = lambda: self.log.append("tables %d" % number)
        self.log.append("cycle %d ends" % number)
        return cycle


@pytest.fixture
def log(monkeypatch):
    events = []
    monkeypatch.setattr(gpu, "wanted", lambda: True)
    monkeypatch.setattr(gpu, "cycle_made", lambda single: events.append("made"))
    monkeypatch.setattr(gpu, "end_cycles", lambda reason: events.append("end"))
    monkeypatch.setattr(gpu, "IDLE", [])
    yield events
    assert gpu.IDLE == []


def run(scripted, n, log, stop=None, error=None):
    def callback(cycle):
        log.append("show %d" % cycle.number)
        if error is not None and error[0] == cycle.number:
            raise error[1]
    return refine.Refinement.run(scripted, n, callback=callback, should_stop=stop)


def test_the_listing_of_a_cycle_is_made_while_the_next_cycle_waits_for_the_card_and_in_the_order_of_the_cycles(log):
    run(Scripted(log, [None] * 3), 3, log)
    assert log == ["cycle 1 starts", "cycle 1 waits for the card", "cycle 1 ends", "made",
                   "cycle 2 starts", "cycle 2 waits for the card", "tables 1", "show 1", "cycle 2 ends", "made",
                   "cycle 3 starts", "cycle 3 waits for the card", "tables 2", "show 2", "cycle 3 ends", "made",
                   "tables 3", "show 3", "end"]


def test_a_cycle_that_does_not_wait_for_the_card_has_the_cycle_before_written_when_it_is_made(log):
    run(Scripted(log, [None] * 3, waits=False), 3, log)
    assert log == ["cycle 1 starts", "cycle 1 ends", "made", "cycle 2 starts", "cycle 2 ends", "tables 1", "show 1", "made",
                   "cycle 3 starts", "cycle 3 ends", "tables 2", "show 2", "made", "tables 3", "show 3", "end"]


def test_without_the_card_the_work_is_not_handed_over(log, monkeypatch):
    monkeypatch.setattr(gpu, "wanted", lambda: False)
    scripted = Scripted(log, [None] * 2)

    def cycle():
        scripted.log.append("cycle")
        scripted.cycles.append(SimpleNamespace(number=len(scripted.cycles) + 1, is_last=False))
        assert not scripted._defer_tables and scripted._tables_job is None
        return scripted.cycles[-1]
    scripted.cycle = cycle
    run(scripted, 2, log)
    assert log == ["cycle", "made", "show 1", "cycle", "made", "show 2", "end"]


def test_an_error_of_the_listing_is_raised_when_the_next_cycle_is_made_and_that_cycle_is_not_written(log):
    mistake = OSError("the listing cannot be written")
    scripted = Scripted(log, [None] * 4)
    with pytest.raises(OSError) as raised:
        run(scripted, 4, log, error=(2, mistake))
    assert raised.value is mistake
    assert "show 2" in log and "show 3" not in log and "tables 3" not in log and "cycle 4 starts" not in log
    assert log[-1] == "cycle 3 ends" and "end" not in log
    assert gpu.IDLE == [] and scripted._tables_job is None and not scripted._defer_tables


def test_an_error_of_the_last_cycles_listing_is_raised_by_run(log):
    mistake = ValueError("last")
    with pytest.raises(ValueError) as raised:
        run(Scripted(log, [None] * 2), 2, log, error=(2, mistake))
    assert raised.value is mistake and "end" not in log


def test_a_cycle_that_stops_with_an_error_has_the_cycle_before_written_first(log):
    stop = RuntimeError("a stop of the cycle")
    scripted = Scripted(log, [None, {"before": stop}])
    with pytest.raises(RuntimeError) as raised:
        run(scripted, 3, log)
    assert raised.value is stop
    assert log == ["cycle 1 starts", "cycle 1 waits for the card", "cycle 1 ends", "made", "cycle 2 starts", "tables 1", "show 1"]
    assert gpu.IDLE == []


def test_an_error_of_the_work_comes_before_the_error_of_the_cycle_that_came_after_it(log):
    mistake = OSError("the listing cannot be written")
    scripted = Scripted(log, [None, {"before": RuntimeError("the cycle")}])
    with pytest.raises(OSError) as raised:
        run(scripted, 3, log, error=(1, mistake))
    assert raised.value is mistake


@pytest.mark.parametrize("signal", [KeyboardInterrupt, SystemExit])
def test_ctrl_c_in_the_cycle_has_the_cycle_before_written_and_goes_on_up(log, signal):
    scripted = Scripted(log, [None, {"before": signal()}])
    with pytest.raises(signal):
        run(scripted, 3, log)
    assert log[-2:] == ["tables 1", "show 1"]


def test_ctrl_c_in_the_listing_while_the_card_is_waited_for_is_raised_at_once(log):
    scripted = Scripted(log, [None] * 3)
    with pytest.raises(KeyboardInterrupt):
        run(scripted, 3, log, error=(1, KeyboardInterrupt()))
    assert "cycle 2 ends" not in log and gpu.IDLE == []


def test_a_name_fin_that_stops_the_run_has_the_cycle_written_before_the_run_ends(log):
    seen = []

    def stop():
        seen.append(len(log))
        return len(seen) == 2
    scripted = Scripted(log, [None] * 5)
    run(scripted, 5, log, stop=stop)
    assert scripted.cycles[-1].number == 2
    assert log[-3:] == ["tables 2", "show 2", "end"] and "cycle 3 starts" not in log


def test_a_check_for_name_fin_that_raises_has_the_cycle_written_first(log):
    def stop():
        raise PermissionError("name.fin cannot be removed")
    scripted = Scripted(log, [None] * 3)
    with pytest.raises(PermissionError):
        run(scripted, 3, log, stop=stop)
    assert log[-2:] == ["tables 1", "show 1"] and "cycle 2 starts" not in log and gpu.IDLE == []


def test_the_cycle_that_is_last_is_written_before_run_returns_and_is_marked_last_before_it_is_written(log):
    scripted = Scripted(log, [None] * 2)
    marks = []

    def callback(cycle):
        marks.append((cycle.number, cycle.is_last))
    refine.Refinement.run(scripted, 2, callback=callback)
    assert marks == [(1, False), (2, True)]


def test_a_cycle_that_is_not_deferred_is_written_where_it_always_was(log):
    scripted = Scripted(log, [None] * 2)

    def cycle():
        number = len(scripted.cycles) + 1
        log.append("cycle %d" % number)
        scripted.cycles.append(SimpleNamespace(number=number, is_last=False))
        return scripted.cycles[-1]
    scripted.cycle = cycle
    run(scripted, 2, log)
    assert log == ["cycle 1", "made", "show 1", "cycle 2", "made", "show 2", "end"]


def test_the_work_is_done_once_and_what_it_holds_is_let_go(log):
    count = []
    job = refine._Deferred(lambda: count.append(1), lambda cycle: count.append(2), SimpleNamespace(number=1))
    job()
    job()
    assert count == [1, 2] and job.work is None and job.callback is None and job.cycle is None and job.error is None


def test_what_is_said_of_the_card_comes_after_the_cycle_that_was_handed_over(log, monkeypatch):
    said = []
    gpu.set_idle(refine._Deferred(lambda: said.append("tables"), lambda cycle: said.append("show"), None))
    gpu._say(lambda text: said.append(text), "the card failed")
    assert said == ["tables", "show", "the card failed"] and gpu.IDLE == []
    gpu._say(lambda text: said.append(text), "again")
    assert said[-1] == "again"


def test_the_state_of_a_cycle_does_not_follow_the_refinement():
    class Free:
        def __init__(self, value):
            self.value = value

    class Structure:
        copied = 0

        def deep_copy_scatterers(self):
            Structure.copied += 1
            return Structure()

    structure = Structure()
    r = SimpleNamespace(_parameter_names=lambda: (("x", "1"),), _parameter_owner=((0, "x"),), _lever_arm={1: 2.0}, su_scale=lambda: 1.5,
                        stored_structure=lambda: structure, free_variables=lambda: {2: 0.5}, free_variable_gradients=lambda: {2: [1.0]},
                        basf_fractions=[Free(0.25)], extinction=Free(0.01), swat=SimpleNamespace(values=[1.0, 2.0]),
                        idle_torsion_rows=lambda: [(3, "H3A")], model=SimpleNamespace(ins="ins", free_variables=[1.0, 0.5], xray_structure=structure))
    state = cycle_tables.State(r)
    r.basf_fractions[0].value = 0.75
    r.extinction.value = 0.5
    r.model.free_variables[1] = 9.0
    r._lever_arm[1] = 5.0
    assert state.basf_fractions[0].value == 0.25 and state.extinction.value == 0.01 and state.model.free_variables == [1.0, 0.5]
    assert state._lever_arm == {1: 2.0} and state.su_scale() == 1.5 and state.free_variables() == {2: 0.5}
    assert state.stored_structure() is not structure and Structure.copied == 1 and state.idle_torsion_rows() == [(3, "H3A")]


def occupancy_jacobian_by_unit_vectors(r):
    """What `Refinement._occupancy_jacobian` was before it took the columns of the sparse matrix: the product of the matrix with a unit vector
    for each column."""
    import numpy as np
    from cctbx.array_family import flex
    pm = r.model.xray_structure.parameter_map()
    owner = {pm[i].occupancy: i for i in range(len(r._display_labels())) if pm[i].occupancy >= 0}
    columns = sorted(owner.items())
    jt = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    jacobian = np.empty((jt.n_rows, len(columns)))
    for k, (column, _) in enumerate(columns):
        unit = flex.double(jt.n_cols, 0)
        unit[column] = 1.0
        jacobian[:, k] = (jt * unit).as_numpy_array()
    return [i for _, i in columns], jacobian


@needs_cpu_kernel
def test_a_run_whose_listing_is_made_while_the_card_waits_is_the_run_without_that(tmp_path, monkeypatch, fake):
    import numpy as np
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    handed, bases, jacobians = [], [], []
    run_idle = gpu.run_idle
    monkeypatch.setattr(gpu, "run_idle", lambda: (handed.append(len(gpu.IDLE)), run_idle())[1])
    defer_base = refine.Refinement._defer_base
    monkeypatch.setattr(refine.Refinement, "_defer_base", lambda self: bases.append(defer_base(self)) or bases[-1])
    occupancy_jacobian = refine.Refinement._occupancy_jacobian

    def checked(self):
        atoms, jacobian = occupancy_jacobian(self)
        expected_atoms, expected = occupancy_jacobian_by_unit_vectors(self)
        jacobians.append(atoms == expected_atoms and np.array_equal(jacobian, expected))
        return atoms, jacobian
    monkeypatch.setattr(refine.Refinement, "_occupancy_jacobian", checked)
    code, screen, lst, res = run_job(tmp_path / "deferred", flags={"gpu": True, "t": 2})
    # the cycles after the first one were listed (and their least-squares objects made) while the card made the next sum
    assert code == 0 and sum(h >= 3 for h in handed) >= 5 and bases.count(True) >= 5      # (the listing, the base, the restraints)
    assert jacobians and all(jacobians)
    handed.clear()
    bases.clear()
    monkeypatch.setattr(refine, "DEFER_TABLES", False)
    code_plain, screen_plain, lst_plain, res_plain = run_job(tmp_path / "plain", flags={"gpu": True, "t": 2})
    assert code_plain == 0 and sum(h >= 2 for h in handed) == 0 and bases.count(True) == 0
    assert same_res(res, res_plain)
    assert steady(lst) == steady(lst_plain) and steady(screen) == steady(screen_plain)


@needs_cpu_kernel
def test_a_cycle_that_goes_on_in_double_precision_in_the_middle_of_the_run_is_listed_as_without_the_hand_over(tmp_path, monkeypatch, fake):
    """The fourth cycle's sum of the card is found to have lost a column (`LostColumn`): the cycle is made again in double precision, and so
    are the cycles after it (the card waits no more).  What is written is the same with the listing handed over to the card's wait and
    without."""
    from takanawa import native_rows
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    real = native_rows.reduced_equations
    calls = []

    def lost(ls):
        calls.append(ls.built_single)
        if ls.built_single and calls.count(True) == 4:
            raise single.LostColumn("after the scale factor was taken out: column 3 keeps 1e-5 of its diagonal (the test)")
        return real(ls)
    monkeypatch.setattr(native_rows, "reduced_equations", lost)
    code, screen, lst, res = run_job(tmp_path / "deferred", flags={"gpu": True, "t": 2})
    assert code == 0 and calls.count(True) >= 4 and False in calls
    calls.clear()
    monkeypatch.setattr(refine, "DEFER_TABLES", False)
    code_plain, screen_plain, lst_plain, res_plain = run_job(tmp_path / "plain", flags={"gpu": True, "t": 2})
    assert code_plain == 0
    assert same_res(res, res_plain) and steady(lst) == steady(lst_plain) and steady(screen) == steady(screen_plain)


def with_and_without_the_hand_over(tmp_path, monkeypatch, reset):
    """The run with the listing handed over to the card's wait is the run without that, the screen's lines of the shifts too; `reset()`
    puts the counter of the failure of the test back between the two."""
    code, screen, lst, res = run_job(tmp_path / "deferred", flags={"gpu": True, "t": 2})
    assert code == 0 and sum("Mean shift/esd" in line for line in steady(screen)) == 10
    reset()
    monkeypatch.setattr(refine, "DEFER_TABLES", False)
    code_plain, screen_plain, lst_plain, res_plain = run_job(tmp_path / "plain", flags={"gpu": True, "t": 2})
    assert code_plain == 0 and same_res(res, res_plain)
    assert steady(lst) == steady(lst_plain) and steady(screen) == steady(screen_plain)


def lose_a_column_in_the_check_of(monkeypatch, cycle):
    """`check_rows` of the cycle `cycle` (the check before the card's sum) raises `LostColumn`; the list of its calls."""
    real = native_rows.check_rows
    calls = []

    def lost(*args, **kwargs):
        calls.append(None)
        if len(calls) == cycle:
            raise single.LostColumn("a column of the float rows is lost (the test)")
        return real(*args, **kwargs)
    monkeypatch.setattr(native_rows, "check_rows", lost)
    return calls


@needs_cpu_kernel
@pytest.mark.parametrize("cycle", [2, 4])
def test_a_column_lost_before_the_sum_of_a_cycle_in_the_middle_of_the_run_is_listed_as_without_the_hand_over(
        tmp_path, monkeypatch, fake, cycle):
    """The cycle is made again in double precision before the card was waited for, so the listing of the cycle before is not made
    yet: it is made before the tables of the new one (the OSF of those is relative to the OSF that the cycle before listed)."""
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    calls = lose_a_column_in_the_check_of(monkeypatch, cycle)
    with_and_without_the_hand_over(tmp_path, monkeypatch, calls.clear)
    assert len(calls) == cycle              # (the cycles after it are in double precision: nothing is checked)


@needs_cpu_kernel
@pytest.mark.parametrize("cycle", [2, 4])
def test_no_memory_for_the_rows_in_the_middle_of_the_run_is_listed_as_without_the_hand_over(tmp_path, monkeypatch, fake, cycle):
    """From the cycle `cycle` on the card has no memory for the rows and makes the product only: that cycle does not wait for the card
    in `Rows.sums`, so the listing of the cycle before is made before its tables are."""
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    real = gpu_rows.Rows.prepare
    calls = []

    def short(self, *args, **kwargs):
        calls.append(None)
        if len(calls) == cycle:
            raise gpu.GpuError("cuMemAlloc (1 MB): CUDA_ERROR_OUT_OF_MEMORY (out of memory)", gpu.CUDA_ERROR_OUT_OF_MEMORY)
        return real(self, *args, **kwargs)
    monkeypatch.setattr(gpu_rows.Rows, "prepare", short)
    with_and_without_the_hand_over(tmp_path, monkeypatch, calls.clear)
    assert len(calls) == cycle              # (the rows are not asked for again)


def events_of_a_run(monkeypatch):
    """The list that a run adds ("starts", n), ("tables", n) and ("written", n) of its cycles to."""
    events = []
    real_cycle, real_tables, real_run = refine.Refinement._cycle, refine.Refinement._make_cycle_tables, refine.Refinement.run

    def cycle(self):
        events.append(("starts", len(self.cycles) + 1))
        return real_cycle(self)

    def tables(self, made, *args, **kwargs):
        events.append(("tables", made.number))
        return real_tables(self, made, *args, **kwargs)

    def run_cycles(self, n_cycles, callback=None, should_stop=None):
        def written(made):
            events.append(("written", made.number))
            if callback is not None:
                callback(made)
        return real_run(self, n_cycles, written, should_stop)
    monkeypatch.setattr(refine.Refinement, "_cycle", cycle)
    monkeypatch.setattr(refine.Refinement, "_make_cycle_tables", tables)
    monkeypatch.setattr(refine.Refinement, "run", run_cycles)
    return events


@needs_cpu_kernel
def test_the_cycles_after_a_sum_of_the_card_was_thrown_away_are_written_when_they_are_made(tmp_path, monkeypatch, fake):
    """After the run went on in double precision (a `LostColumn` found after the card's sum of the fourth cycle) the card is not
    waited for: nothing is handed over, and every cycle is written before the next one starts."""
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    real = native_rows.reduced_equations
    calls = []

    def lost(ls):
        calls.append(ls.built_single)
        if ls.built_single and calls.count(True) == 4:
            raise single.LostColumn("after the scale factor was taken out: column 3 keeps 1e-5 of its diagonal (the test)")
        return real(ls)
    monkeypatch.setattr(native_rows, "reduced_equations", lost)
    events = events_of_a_run(monkeypatch)
    code, screen, lst, res = run_job(tmp_path, flags={"gpu": True, "t": 2})
    assert code == 0 and [n for what, n in events if what == "written"] == list(range(1, 11))
    assert events.index(("written", 2)) > events.index(("starts", 3))          # (handed over while the card made the sums)
    late = [n for n in range(4, 10) if events.index(("written", n)) > events.index(("starts", n + 1))]
    assert late == []


@needs_cpu_kernel
def test_an_error_of_a_listing_made_before_the_tables_of_a_cycle_is_raised_when_that_cycle_is_made(monkeypatch, fake):
    """The listing of the third cycle is made in the fourth one, which does not wait for the card: what it raises is kept and
    `Refinement.run` raises it, as for a listing made in the card's wait."""
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    monkeypatch.setattr(gpu, "PLAN", gpu.Plan(True, True))
    r = refinement_of("2243923")                    # (which builds the matrix once itself)
    lose_a_column_in_the_check_of(monkeypatch, 4)
    events = events_of_a_run(monkeypatch)
    mistake = OSError("the listing cannot be written")

    def callback(made):
        if made.number == 3:
            raise mistake
    with pytest.raises(OSError) as raised:
        r.run(10, callback=callback)
    assert raised.value is mistake and len(r.cycles) == 4 and gpu.IDLE == []
    assert events.index(("written", 3)) < events.index(("tables", 4))
    assert ("written", 4) not in events and ("starts", 5) not in events


@needs_cpu_kernel
@pytest.mark.parametrize("what", ["State", "Solved"])
def test_the_state_of_a_cycle_that_cannot_be_kept_is_the_warning_of_the_tables(tmp_path, monkeypatch, fake, what):
    """What is kept for the tables that are made later is part of the tables: what goes wrong in it is their warning in the listing, and
    the run goes on, as when the tables themselves cannot be made."""
    monkeypatch.setattr(gpu, "SMALL", 1.0)

    def refuse(*args, **kwargs):
        raise MemoryError("no room (the test)")
    monkeypatch.setattr(getattr(cycle_tables, what), "__init__", refuse)
    code, screen, lst, res = run_job(tmp_path / "deferred", flags={"gpu": True, "t": 2})
    assert code == 0 and "could not be made: MemoryError: no room (the test)" in lst
    monkeypatch.setattr(refine, "DEFER_TABLES", False)
    monkeypatch.setattr(cycle_tables, "cycle_tables", refuse)
    code_plain, screen_plain, lst_plain, res_plain = run_job(tmp_path / "plain", flags={"gpu": True, "t": 2})
    assert code_plain == 0 and same_res(res, res_plain)
    assert steady(lst) == steady(lst_plain) and steady(screen) == steady(screen_plain)


@needs_cpu_kernel
def test_a_torsion_angle_that_nothing_moves_is_listed_with_the_hand_over(tmp_path, monkeypatch, fake):
    """AFIX 7 on a parent without a bond: the rows of the tables are the same from the snapshot (`cycle_tables.State`)."""
    from test_riding_controls import run_job as run_group, turning_group
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    snapshots = []
    state = cycle_tables.State
    monkeypatch.setattr(cycle_tables, "State", lambda r: snapshots.append(r) or state(r))
    lst, screen = run_group(tmp_path, turning_group(), ["CONN 0 C1"], cycles=4, threads=2, flags={"gpu": True, "t": 2})
    rows = [" ".join(row.split()) for row in lst.splitlines() if " tors H1A" in row]
    assert snapshots and len(rows) == 4 and all(row.endswith("0.00000 9.99999 0.000 tors H1A") for row in rows), screen
    assert "could not be made" not in lst + screen
