"""Pages: New analysis (wizard), Results history, Example results, Help, single-run view."""
from __future__ import annotations

import html
import os
from contextlib import contextmanager
from pathlib import Path
from urllib.parse import quote

from nicegui import run, ui

from gui import theme, util, views
from gui.backend import (DEMO_EXPRESSION, DEMO_METADATA, DEMO_TARGETS, EXAMPLES_ROOT, RESULTS_ROOT, core,
                         install_gurobi, mock_allowed, probe_gurobi)
from gui.jobs import JOBS, SESSION, Job, Session
from gui.views import busy, note, tag

APP_TITLE = "Human-GEM iMAT"
EXAMPLE_LABEL = "Example results — synthetic 4 control + 4 AD demo, produced with Gurobi"
GLPK_WARNING = ("GLPK (free) is supported but very slow on the full Human-GEM model — expect a long run per "
                "sample (often more than 10 minutes). Gurobi is strongly recommended (free academic licenses "
                "are available).")
PREFS = {"dark": False}
STEPS = ((1, "Data"), (2, "Groups"), (3, "Solver"), (4, "Run"), (5, "Results"), (6, "Target list"))


# --------------------------------------------------------------------------- shell

@contextmanager
def frame(active: str):
    theme.apply()
    ui.page_title(APP_TITLE)
    dark = ui.dark_mode(PREFS["dark"])

    def toggle_dark() -> None:
        PREFS["dark"] = not PREFS["dark"]
        dark.set_value(PREFS["dark"])
        dark_button.props(f"icon={'light_mode' if PREFS['dark'] else 'dark_mode'}")

    with ui.header().classes("app-header"):
        menu = ui.button(icon="menu").props("flat round dense aria-label='Menu'").classes("lt-md btn-quiet")
        ui.html(theme.LOGO, sanitize=False)
        with ui.row().classes("items-baseline gap-3 no-wrap min-w-0"):
            ui.label(APP_TITLE).classes("brand-name")
            ui.label("reaction activity from gene expression").classes("brand-sub gt-sm")
        ui.space()
        status = ui.button("", on_click=lambda: _goto_job()).props("flat no-caps dense").classes("btn-quiet")
        dark_button = ui.button(on_click=toggle_dark).props(
            f"flat round dense icon={'light_mode' if PREFS['dark'] else 'dark_mode'}").classes("btn-quiet") \
            .tooltip("Switch light / dark")

    def update_status() -> None:
        job = JOBS.current
        if job and job.running:
            status.text = f"Running: {job.stage_text()}"
            status.props("icon=sync")
            status.visible = True
        else:
            status.visible = False

    update_status()
    ui.timer(1.0, update_status)

    with ui.left_drawer(value=None, fixed=True).props("width=232 breakpoint=1000 bordered=false") \
            .classes("app-drawer q-pt-md") as drawer:
        for key, label, icon, url in (("new", "New analysis", "add_circle_outline", "/"),
                                      ("history", "Results history", "history", "/history"),
                                      ("examples", "Example results", "auto_awesome_mosaic", "/examples"),
                                      ("help", "Help", "help_outline", "/help")):
            with ui.link(target=url).classes("nav-link" + (" active" if key == active else "")):
                ui.icon(icon)
                ui.label(label)
        ui.space()
        ui.label("Human-GEM 1.12.0 with COBAMP and TROPPO iMAT. For research use, not for clinical decisions.") \
            .classes("nav-foot")
    menu.on_click(drawer.toggle)
    with ui.column().classes("page gap-6"):
        yield


def _goto_job() -> None:
    job = JOBS.current
    if job is not None:
        SESSION.step = 4 if job.kind == "baseline" else 6
    ui.navigate.to("/")


def page_heading(title: str, lead: str | None = None) -> None:
    with ui.column().classes("gap-2"):
        ui.label(title).classes("t-title")
        if lead:
            ui.label(lead).classes("t-lead")


# --------------------------------------------------------------------------- wizard

class Wizard:
    def __init__(self) -> None:
        self.s: Session = SESSION
        self.rendered_version = -1
        self.busy_expression = False
        self.busy_metadata = False
        self.busy_targets = False
        self.checking_gurobi = False
        self.checking_license = False
        self.installing_gurobi = False
        self.path_inputs: dict[str, str] = {}
        self.replacing: set[str] = set()
        self.anchor = ui.element("div").style("display:none")
        self.build()
        with self.anchor:
            ui.timer(0.7, self.watch)

    def build(self) -> None:
        page_heading("New analysis",
                     "Turn a gene-expression matrix into per-sample metabolic reaction activity with Human-GEM "
                     "and iMAT, then compare your case and control groups. Your input files are never changed.")
        self.s.furthest = max(self.s.furthest, self.s.step)
        with ui.element("div").classes("panel panel-tight"):
            self.stepper()
        self.body()
        self.rendered_version = self.s.version

    def refresh(self) -> None:
        self.s.furthest = max(self.s.furthest, self.s.step)
        self.stepper.refresh()
        self.body.refresh()
        self.rendered_version = self.s.version

    def watch(self) -> None:
        if self.s.version != self.rendered_version:
            self.refresh()

    def go(self, step: int) -> None:
        if self.reachable(step):
            self.s.step = step
            self.refresh()

    def reachable(self, step: int) -> bool:
        s = self.s
        if s.source_run and step <= 3:
            return True
        return {1: True, 2: s.data_ready(), 3: s.groups_ready(), 4: s.groups_ready() and s.solver_ready(),
                5: s.baseline is not None or s.baseline_run is not None, 6: s.baseline_run is not None}[step] or \
            (step == 4 and JOBS.of("baseline") is not None)

    def done(self, step: int) -> bool:
        s = self.s
        if s.source_run and step <= 3:
            return True
        if step >= max(s.furthest, s.step) and step < 4:
            return False
        return {1: s.data_ready(), 2: s.groups_ready(), 3: s.groups_ready() and s.solver_ready(),
                4: s.baseline_run is not None, 5: s.baseline_run is not None, 6: s.target_run is not None}[step]

    @ui.refreshable_method
    def stepper(self) -> None:
        with ui.element("nav").classes("pathway").props('aria-label="Analysis steps"'):
            for number, label in STEPS:
                if number > 1:
                    classes = "pw-edge" + (" done" if self.done(number - 1) else "") + (" optional" if number == 6 else "")
                    ui.element("div").classes(classes)
                state = "current" if number == self.s.step else ("done" if self.done(number) else "")
                can = self.reachable(number) and number != self.s.step
                with ui.element("button").classes(
                        f"pw-step {state} {'can' if can else ''} {'optional' if number == 6 else ''}") \
                        .props(f'type=button aria-current={"step" if state == "current" else "false"}'
                               + ("" if can or number == self.s.step else " disabled")) as button:
                    with ui.element("span").classes("pw-node"):
                        if state == "done":
                            ui.icon("check").style("font-size: 17px")
                        else:
                            ui.label(str(number))
                    ui.label(label + (" (optional)" if number == 6 and state == "current" else "")).classes("pw-label")
                    if self.s.source_run and number <= 3:
                        ui.label(f"from {self.s.source_run}").classes("pw-from")
                if can:
                    button.on("click", lambda n=number: self.go(n))

    @ui.refreshable_method
    def body(self) -> None:
        with ui.column().classes("gap-5 w-full"):
            if self.s.source_run and self.s.step <= 3:
                self.source_summary()
                return
            {1: self.step_data, 2: self.step_groups, 3: self.step_solver, 4: self.step_run,
             5: self.step_results, 6: self.step_targets}[self.s.step]()

    def source_summary(self) -> None:
        s = self.s
        run = s.baseline_run or {}
        counts = (s.metadata_info or {}).get("counts") or {}
        with ui.element("div").classes("panel"):
            with ui.row().classes("items-center gap-2 flex-wrap"):
                ui.label(f"Inputs from {s.source_run}").classes("t-h2")
                tag("Read-only")
            ui.label("This analysis continues a finished expression-only run from Results history, so its data, "
                     "groups and solver are fixed. Start a new analysis to change them.").classes("t-body")
            views.kv((("Prepared expression", str((s.step2 or {}).get("output", "—")), True),
                      ("Metadata", str(s.metadata_path or "—"), True),
                      ("Groups", f"{s.control_label} ({counts.get(s.control_label, '—')}) versus "
                                 f"{s.case_label} ({counts.get(s.case_label, '—')})", False),
                      ("Solver", str(run.get("solver") or "—"), False),
                      ("Altered reactions", "BH-adjusted Fisher p < 0.05" if s.reaction_filter == "bh"
                       else "Raw Fisher p < 0.05", False),
                      ("Baseline run", str(run.get("path") or "—"), True))).classes("q-mt-sm")
            with ui.row().classes("gap-2 q-mt-md"):
                ui.button("Go to target list", on_click=lambda: self.go(6)) \
                    .props("unelevated icon-right=arrow_forward").classes("btn-primary")
                ui.button("Start a new analysis", icon="restart_alt", on_click=self.new_analysis).props("flat")

    def locked_note(self) -> bool:
        if JOBS.busy:
            note("info", "An analysis is running. Inputs are locked until it finishes or is cancelled. "
                 "You can follow it in the Run step.", title="Inputs locked")
            return True
        return False

    def nav_row(self, back: int | None, forward: int | None, label: str, enabled: bool,
                hint: str | None = None) -> None:
        with ui.row().classes("w-full items-center justify-between gap-3 rule-top"):
            if back:
                ui.button("Back", icon="arrow_back", on_click=lambda: self.go(back)).props("flat").classes("btn-quiet")
            else:
                ui.element("span")
            with ui.row().classes("items-center gap-3"):
                if hint and not enabled:
                    ui.label(hint).classes("t-small")
                if forward is not None:
                    button = ui.button(label, on_click=lambda: self.go(forward)) \
                        .props("unelevated icon-right=arrow_forward").classes("btn-primary")
                    button.set_enabled(enabled)

    # ---------------------------------------------------------------- step 1: data

    def step_data(self) -> None:
        s = self.s
        locked = self.locked_note()
        with ui.element("div").classes("panel"):
            with ui.row().classes("items-start justify-between w-full gap-4 flex-wrap"):
                with ui.column().classes("gap-1 min-w-0").style("flex: 1 1 380px"):
                    ui.label("Your data").classes("t-h2")
                    ui.label("Provide a gene-expression matrix and a sample metadata file, both tab-separated. "
                             "Or try the tool first with the bundled synthetic cohort.").classes("t-body")
                demo = ui.button("Use demo data (4 control + 4 AD, synthetic)", icon="science",
                                 on_click=self.use_demo).props("outline")
                demo.set_enabled(not locked)
            if s.using_demo:
                note("info", "The demo cohort is synthetic practice data. Its results are not biological or "
                     "clinical findings.", title="Demo data selected")
        self.file_panel("expression", "Expression matrix",
                        "Genes in rows, samples in columns (.tsv or .tsv.gz).", locked)
        self.file_panel("metadata", "Sample metadata",
                        "Two columns: sample_id and group (.tsv).", locked)
        with ui.expansion("File format examples", icon="table_view").classes("w-full panel panel-tight"):
            views.format_examples()
        self.nav_row(None, 2, "Continue to groups", s.data_ready(),
                     "Add both files without errors to continue.")

    def file_panel(self, kind: str, title: str, subtitle: str, locked: bool) -> None:
        s = self.s
        path = getattr(s, f"{kind}_path")
        info = getattr(s, f"{kind}_info")
        error = getattr(s, f"{kind}_error")
        checking = getattr(self, f"busy_{kind}")
        with ui.element("div").classes("panel"):
            with ui.row().classes("items-center justify-between w-full gap-2 flex-wrap"):
                with ui.column().classes("gap-0"):
                    ui.label(title).classes("t-h2")
                    ui.label(subtitle).classes("t-small")
                if path is not None:
                    status_tag = ("Checking…", "") if checking else (("Needs attention", "err") if error or (
                        info and info.get("problems")) else ("Ready", "ok") if info else ("", ""))
                    if status_tag[0]:
                        tag(*status_tag)
            ready = bool(info) and not error and not (info or {}).get("problems")
            if ready and kind not in self.replacing and not locked:
                ui.button("Replace file", icon="swap_horiz",
                          on_click=lambda k=kind: (self.replacing.add(k), self.refresh())) \
                    .props("flat dense").classes("btn-quiet self-start")
            elif not locked:
                self.source_row(kind, "Drop a file here, or click to choose one", ".tsv,.gz,.txt,.tsv.gz",
                                "expression.tsv.gz" if kind == "expression" else "metadata.tsv")
            if path is not None:
                self.file_row(getattr(s, f"{kind}_name"), path, icon=True)
            if checking:
                busy("Checking the file…")
            elif error:
                note("error", html.escape(error), title="This file cannot be used yet")
            elif info and kind == "expression":
                self.expression_summary(info)
            elif info and kind == "metadata":
                self.metadata_summary(info)

    def expression_summary(self, info: dict) -> None:
        samples = info.get("samples") or []
        views.readout([(util.fmt_int(len(samples)), "Samples (columns)", True),
                       (util.fmt_int(info.get("genes")), "Gene rows", False),
                       (util.fmt_int(info.get("protein_coding")), "Protein-coding genes kept", False)])
        preview = info.get("preview") or []
        if preview:
            header = list(preview[0])
            ui.label("First rows (first 6 columns)").classes("t-small")
            cols = [{"name": h, "field": h, "label": h, "align": "left"} for h in header]
            rows = [dict(r, _i=i) for i, r in enumerate(preview)]
            ui.table(columns=cols, rows=rows, row_key="_i").classes("data-table preview-table") \
                .props("flat dense hide-bottom")

    def metadata_summary(self, info: dict) -> None:
        counts = info.get("counts") or {}
        with ui.row().classes("gap-2 flex-wrap items-center"):
            for label, count in counts.items():
                tag(f"{label}: {count} samples")
        problems = info.get("problems") or []
        if problems:
            views.problem_list(problems, "Fix these metadata problems to continue")
        elif self.s.expression_info is None:
            note("info", "Add the expression matrix too, so sample IDs can be matched.")
        else:
            note("ok", "Sample IDs match the expression columns.")

    def source_row(self, kind: str, label: str, accept: str, example: str, extra=None) -> None:
        """Drop zone plus a typed-path field for one input file (expression, metadata or targets)."""
        with ui.row().classes("w-full gap-4 items-stretch flex-wrap q-mt-sm"):
            with ui.element("div").classes("dropzone").style("flex: 1 1 300px; min-width: 0"):
                ui.upload(label=label, auto_upload=True, max_file_size=4 * 1024 ** 3,
                          on_upload=lambda e: self.uploaded(kind, e),
                          on_rejected=lambda: ui.notify("That file was rejected (too large).", type="negative")) \
                    .props(f'accept="{accept}" flat bordered=false hide-upload-btn color=transparent text-color=primary') \
                    .classes("w-full")
            with ui.column().classes("gap-2").style("flex: 1 1 300px; min-width: 0"):
                ui.label("Or use a file on this computer").classes("t-small")
                field = ui.input(placeholder="/path/to/" + example, value=self.path_inputs.get(kind, "")) \
                    .props("outlined dense clearable").classes("w-full")
                field.on_value_change(lambda e: self.path_inputs.__setitem__(kind, e.value or ""))
                field.on("keydown.enter", lambda: self.use_path(kind))
                with ui.row().classes("gap-2"):
                    ui.button("Use this path", on_click=lambda: self.use_path(kind)).props("outline")
                    if extra is not None:
                        extra()

    @staticmethod
    def file_row(name: str | None, path: Path, icon: bool = False) -> None:
        with ui.row().classes("items-center gap-2 w-full q-mt-sm"):
            symbol = '<i class="q-icon material-icons" aria-hidden="true">description</i>' if icon else ""
            ui.html(f'<span class="file-chip">{symbol}<span>{html.escape(name or path.name)}</span></span>',
                    sanitize=False)
            ui.label(str(path)).classes("t-path min-w-0").style("flex: 1 1 200px")

    async def uploaded(self, kind: str, event) -> None:
        if JOBS.busy:
            ui.notify("Inputs are locked while an analysis runs.", type="warning")
            return
        destination = self.s.upload_folder() / f"{kind}_{util.safe_name(event.file.name)}"
        await event.file.save(destination)
        event.sender.reset()
        await (self.set_targets(destination, event.file.name) if kind == "targets"
               else self.set_file(kind, destination, event.file.name, demo=False))

    async def use_path(self, kind: str) -> None:
        if JOBS.busy:
            ui.notify("Inputs are locked while an analysis runs.", type="warning")
            return
        raw = (self.path_inputs.get(kind) or "").strip().strip('"').strip("'")
        if not raw:
            ui.notify(f"Type the location of {'the target list' if kind == 'targets' else 'the file'} first.",
                      type="warning")
            return
        path = Path(raw).expanduser()
        await (self.set_targets(path, None) if kind == "targets" else self.set_file(kind, path, None, demo=False))

    async def use_demo(self) -> None:
        if JOBS.busy:
            return
        await self.set_file("expression", DEMO_EXPRESSION, None, demo=True, refresh=False)
        await self.set_file("metadata", DEMO_METADATA, None, demo=True)
        if self.s.data_ready():
            with self.anchor:
                ui.notify("Demo data loaded: 4 control and 4 AD samples (synthetic).", type="positive")

    async def set_file(self, kind: str, path: Path, name: str | None, demo: bool, refresh: bool = True) -> None:
        s = self.s
        if self.busy_expression or self.busy_metadata:  # an older check would overwrite this file's result
            ui.notify("A file is still being checked. Try again in a moment.", type="warning")
            return
        self.replacing.discard(kind)
        if demo:
            self.path_inputs.pop(kind, None)
        path = path.resolve() if path.exists() else path
        setattr(s, f"{kind}_path", path)
        setattr(s, f"{kind}_name", name)
        setattr(s, f"{kind}_info", None)
        setattr(s, f"{kind}_error", None)
        if kind == "expression":
            s.using_demo = demo
        elif not demo:
            s.using_demo = False
        s.reset_downstream(1)
        setattr(self, f"busy_{kind}", True)
        self.refresh()
        try:
            if kind == "expression":
                s.expression_info = await run.io_bound(core.inspect_expression, path)
            if s.metadata_path is not None and (kind == "metadata" or s.metadata_info or s.metadata_error):
                self.busy_metadata = True
                samples = (s.expression_info or {}).get("samples")
                try:
                    s.metadata_info = await run.io_bound(core.inspect_metadata, s.metadata_path, samples)
                    s.metadata_error = None
                except (core.InputError, OSError, ValueError) as exc:
                    s.metadata_info, s.metadata_error = None, _plain_error(exc)
        except (core.InputError, OSError, ValueError) as exc:
            setattr(s, f"{kind}_error", _plain_error(exc))
        finally:
            self.busy_expression = self.busy_metadata = False
        if s.metadata_info and s.control_label is None:
            s.control_label = s.metadata_info.get("suggested_control")
        s.touch()
        if refresh:
            self.refresh()

    # ---------------------------------------------------------------- step 2: groups

    def step_groups(self) -> None:
        s = self.s
        info = s.metadata_info or {}
        labels = info.get("labels") or []
        counts = info.get("counts") or {}
        locked = self.locked_note()
        with ui.element("div").classes("panel"):
            ui.label("Which group is the control?").classes("t-h2")
            ui.label("Controls stay unchanged and form the reference. The other group is your case group; "
                     "it is compared with the controls, and only case samples can be targets in the optional "
                     "zeroing step.").classes("t-body")
            suggested = info.get("suggested_control")
            if suggested and s.control_label == suggested:
                note("info", f"Detected <b>{html.escape(suggested)}</b> as the control label. Change it below if "
                     "that is not right.")
            elif not suggested:
                note("warn", "The control label could not be recognised automatically (common names are control, "
                     "ctrl, healthy, normal). Choose it below.", title="Choose the control group")
            select = ui.select(labels, value=s.control_label, label="Control group (unchanged)",
                               on_change=lambda e: self.set_control(e.value)) \
                .props("outlined").classes("q-mt-sm").style("min-width: 260px; max-width: 420px")
            select.set_enabled(not locked)
            with ui.row().classes("w-full gap-4 q-mt-md flex-wrap"):
                for label in labels:
                    role = "control" if label == s.control_label else "case"
                    with ui.element("div").classes("group-card"):
                        with ui.row().classes("items-center gap-2 no-wrap"):
                            ui.html(f'<span class="swatch sw-{role}"></span>', sanitize=False)
                            ui.label(label).classes("group-name")
                        ui.label(util.fmt_int(counts.get(label))).classes("group-count q-mt-xs")
                        ui.label(("Control group: reference, never changed" if role == "control" else
                                  "Case group: compared with the controls") if s.control_label else "samples") \
                            .classes("t-small")
        if s.groups_ready():
            n_control, n_case = counts.get(s.control_label, 0), counts.get(s.case_label, 0)
            floor = util.min_fisher_p(n_case, n_control)
            if floor >= 0.05:
                note("warn", f"With {n_control} control and {n_case} case samples the smallest possible Fisher "
                     f"p-value is {floor:.3g}, so no reaction can reach p &lt; 0.05. The run still works and "
                     "produces activity tables, but statistics need more samples per group.",
                     title="Too few samples for significant results")
            elif min(n_control, n_case) < 4:
                note("warn", f"Small groups ({n_control} vs {n_case}): the smallest possible Fisher p-value is "
                     f"{floor:.3g}. Results will be fragile.")
        self.nav_row(1, 3, "Continue to solver", s.groups_ready(), "Choose the control group to continue.")

    def set_control(self, value: str | None) -> None:
        self.s.control_label = value
        self.s.reset_downstream(3)
        self.refresh()

    # ---------------------------------------------------------------- step 3: solver

    def step_solver(self) -> None:
        s = self.s
        locked = self.locked_note()
        if s.gurobi is None and not self.checking_gurobi:
            with self.anchor:
                ui.timer(0.05, self.check_gurobi, once=True)
        with ui.element("div").classes("panel"):
            ui.label("Choose the solver").classes("t-h2")
            ui.label("iMAT solves one optimisation problem per sample on the full Human-GEM model. "
                     "Gurobi is strongly recommended: it solves the full model quickly. GLPK is free but very slow.").classes("t-body")
            if self.checking_gurobi or s.gurobi is None:
                busy("Checking whether Gurobi can start on this computer…").classes("q-mt-sm")
                return
            works = bool(s.gurobi.get("license_works"))
            with ui.column().classes("gap-3 w-full q-mt-sm"):
                if works:
                    self.choice("GUROBI", "Gurobi (recommended)",
                                "A working Gurobi license was found on this computer.", locked)
                elif not s.gurobi.get("package", True):
                    note("warn", "The Gurobi Python package is not installed yet. It is installed once, on "
                         "request (internet needed); then the tool checks for a license again.",
                         title="Gurobi package not installed")
                    if self.installing_gurobi:
                        busy("Installing the Gurobi Python package (one time)…")
                    else:
                        ui.button("Install the Gurobi package and check again", icon="download",
                                  on_click=self.ensure_gurobi_package).props("outline").set_enabled(not locked)
                else:
                    note("warn", html.escape(s.gurobi.get("message") or "Gurobi is not available."),
                         title="No working Gurobi license found")
                self.choice("GUROBI_LIC", "Gurobi with a license file",
                            "Point to your gurobi.lic file. It stays where it is; only its location is used "
                            "for this run.", locked, extra=self.license_box)
                self.choice("GLPK", "GLPK (free, built in)",
                            "No license needed. Supported, but very slow on the full model.", locked)
                if mock_allowed():
                    self.choice("MOCK", "Mock solver (testing only)",
                                "Fast deterministic fake iMAT. Outputs are labelled solver=MOCK. "
                                "Never use for real results.", locked)
            if s.solver_choice == "GLPK":
                note("warn", html.escape(GLPK_WARNING), title="GLPK is very slow")
        self.analysis_options(locked)
        self.nav_row(2, 4, "Continue to run", s.solver_ready() and s.groups_ready(),
                     "Choose a solver that is ready to use.")

    def analysis_options(self, locked: bool) -> None:
        s = self.s
        with ui.element("div").classes("panel"):
            ui.label("Altered reaction selection").classes("t-h2")
            ui.label("Which reactions count as altered between the groups and feed the reporter-like pathway "
                     "analysis.").classes("t-body")
            with ui.column().classes("gap-3 w-full q-mt-sm"):
                self.choice("raw", "Raw Fisher p < 0.05 (recommended)",
                            "Reactions with a raw two-sided Fisher p-value below 0.05. This is the tool's "
                            "original, verified behaviour.", locked, current=s.reaction_filter,
                            pick=self.pick_filter)
                self.choice("bh", "BH-adjusted Fisher p < 0.05 (not recommended)",
                            "BH correction across ~13,000 reactions is very conservative; with small cohorts it "
                            "often leaves no altered reactions for the pathway analysis.", locked,
                            current=s.reaction_filter, pick=self.pick_filter)
            with ui.expansion("Advanced", icon="tune").classes("w-full q-mt-sm"):
                with ui.row().classes("items-center gap-4 flex-wrap"):
                    ui.label("Parallel workers").classes("t-h3")
                    toggle = ui.toggle({0: "Auto", 1: "1", 2: "2"}, value=s.workers or 0,
                                       on_change=lambda e: setattr(s, "workers", int(e.value) or None)) \
                        .props("no-caps unelevated toggle-color=primary")
                    toggle.set_enabled(not locked)
                ui.label("Each worker loads the full model and needs about 5 GB of RAM. Auto uses two workers "
                         "when the computer has enough memory.").classes("t-small")

    def pick_filter(self, key: str) -> None:
        if self.s.reaction_filter != key:
            self.s.reaction_filter = key
            self.s.reset_downstream(4)
            self.refresh()

    def choice(self, key: str, title: str, text: str, locked: bool, extra=None, current=None, pick=None) -> None:
        selected = (self.s.solver_choice if current is None else current) == key
        pick = pick or self.pick_solver
        with ui.element("div").classes("choice" + (" selected" if selected else "") + (" disabled" if locked else "")) \
                .props('role=radio tabindex=0 aria-checked=' + ("true" if selected else "false")) as card:
            with ui.row().classes("items-start gap-3 no-wrap w-full"):
                ui.element("span").classes("radio-dot")
                with ui.column().classes("gap-1 min-w-0 w-full"):
                    ui.label(title).classes("t-h3")
                    ui.label(text).classes("t-small")
                    if extra is not None and selected:
                        extra(locked)
        if not locked:
            card.on("click", lambda: pick(key))
            card.on("keydown.enter", lambda: pick(key))

    def pick_solver(self, key: str) -> None:
        if self.s.solver_choice != key:
            self.s.solver_choice = key
            self.s.reset_downstream(4)
            self.refresh()

    def license_box(self, locked: bool) -> None:
        s = self.s
        with ui.row().classes("w-full items-center gap-2 q-mt-xs flex-wrap").on("click.stop", lambda: None):
            field = ui.input(placeholder="/home/you/gurobi.lic", value=s.license_path) \
                .props("outlined dense").classes("min-w-0").style("flex: 1 1 260px")
            field.on_value_change(lambda e: setattr(s, "license_path", e.value or ""))
            field.on("keydown.enter", self.check_license)
            ui.button("Check license", icon="key", on_click=self.check_license).props("outline dense")
        if self.installing_gurobi:
            busy("Installing the Gurobi Python package (one time)… This needs internet access and can take "
                 "a minute.")
        elif self.checking_license:
            busy("Starting Gurobi with this license…")
        elif s.license_status is not None:
            ok = bool(s.license_status.get("license_works"))
            note("ok" if ok else "error", html.escape(s.license_status.get("message") or ""))

    async def check_gurobi(self) -> None:
        if self.checking_gurobi or self.s.gurobi is not None:
            return
        self.checking_gurobi = True
        self.s.gurobi = await _gurobi_status()
        self.checking_gurobi = False
        if self.s.solver_choice is None and self.s.gurobi.get("license_works"):
            self.s.solver_choice = "GUROBI"
        self.s.touch()
        self.refresh()

    async def ensure_gurobi_package(self) -> bool:
        """Install gurobipy once if it is missing (shown with a spinner); False if that failed."""
        s = self.s
        if s.gurobi is None:
            s.gurobi = await _gurobi_status()
        if s.gurobi.get("package", True):
            return True
        self.installing_gurobi = True
        self.refresh()
        try:
            ok = await run.io_bound(install_gurobi)
        except Exception as exc:  # noqa: BLE001
            ok, error = False, str(exc)
        else:
            error = ""
        self.installing_gurobi = False
        if not ok:
            s.license_status = {"license_works": False,
                                "message": "The Gurobi Python package could not be installed. Check the internet "
                                           "connection and try again, or choose GLPK." + (f" ({error})" if error else "")}
            with self.anchor:  # the license box (which shows license_status) may not be open
                ui.notify(s.license_status["message"], type="negative")
            s.touch()
            self.refresh()
            return False
        s.gurobi = await _gurobi_status(package=True)
        if s.gurobi.get("license_works") and s.solver_choice in (None, "GUROBI_LIC"):
            s.solver_choice = "GUROBI"
        s.touch()
        self.refresh()
        return True

    async def check_license(self) -> None:
        s = self.s
        raw = s.license_path.strip().strip('"').strip("'")
        if not raw:
            ui.notify("Type the location of your gurobi.lic file first.", type="warning")
            return
        if not await self.ensure_gurobi_package():
            return
        self.checking_license = True
        self.refresh()
        s.license_status = await _gurobi_status(Path(raw).expanduser(), package=True, what="License check")
        self.checking_license = False
        s.touch()
        self.refresh()

    # ---------------------------------------------------------------- step 4: run

    def setup_summary(self) -> None:
        s = self.s
        counts = (s.metadata_info or {}).get("counts") or {}
        views.kv((("Expression", s.expression_name or (s.expression_path.name if s.expression_path else "—"), False),
                  ("Metadata", s.metadata_name or (s.metadata_path.name if s.metadata_path else "—"), False),
                  ("Groups", f"{s.control_label} ({counts.get(s.control_label, 0)}) versus "
                             f"{s.case_label} ({counts.get(s.case_label, 0)})", False),
                  ("Solver", {"GUROBI": "Gurobi", "GUROBI_LIC": "Gurobi (license file)", "GLPK": "GLPK",
                              "MOCK": "Mock (testing only)"}.get(s.solver_choice or "", "—"), False),
                  ("Altered reactions", "BH-adjusted Fisher p < 0.05 (not recommended)" if s.reaction_filter == "bh"
                   else "Raw Fisher p < 0.05", False),
                  ("Parallel workers", str(s.workers) if s.workers else "Auto", False),
                  ("Results go to", str(RESULTS_ROOT), True)))

    def step_run(self) -> None:
        s = self.s
        job = JOBS.of("baseline")
        with ui.element("div").classes("panel"):
            with ui.row().classes("items-start justify-between w-full gap-3 flex-wrap"):
                with ui.column().classes("gap-1 min-w-0"):
                    ui.label("Run the expression-only analysis").classes("t-h2")
                    ui.label("Prepares expression, scores reactions, solves iMAT per sample "
                             f"({self.workers_text(job)}), then runs Fisher tests, the reporter-like pathway "
                             "analysis and three plots.").classes("t-body")
                if not JOBS.busy:
                    start = ui.button("Start analysis" if not job else "Start again", icon="play_arrow",
                                      on_click=self.start_baseline).props("unelevated size=md").classes("btn-primary")
                    start.set_enabled(s.groups_ready() and s.solver_ready())
            if JOBS.busy and JOBS.current.kind != "baseline":
                note("info", "The target-zeroing stage is running. Follow it in step 6.")
            elif job is None:
                self.setup_summary()
                if s.solver_choice == "GLPK":
                    note("warn", html.escape(GLPK_WARNING), title="Expect a long run")
                note("info", "Finished samples are saved as checkpoints, so if you cancel or the computer stops, "
                     "a new run with the same samples reuses them. You can close this tab; the run continues "
                     "while the app is open.")
            else:
                if job.status == "failed":
                    note("error", html.escape(job.error or "Unknown error"),
                         title="The input needs a fix" if job.error_kind == "input" else "The run stopped")
                    with ui.row().classes("gap-2"):
                        ui.button("Back to data", icon="arrow_back", on_click=lambda: self.go(1)).props("flat")
                elif job.status == "cancelled":
                    note("info", "Run cancelled. Finished sample checkpoints are kept, so starting again with the "
                         "same samples reuses them.", title="Cancelled")
                elif job.status == "done":
                    note("ok", "The analysis finished.", title="Done")
                    ui.button("View results", icon="insights", on_click=lambda: self.go(5)) \
                        .props("unelevated").classes("btn-primary")
                views.RunPanel("baseline", timer_parent=self.anchor)
        if not JOBS.busy:
            self.nav_row(3, 5 if s.baseline_run else None, "View results", True)

    def workers_text(self, job: Job | None) -> str:
        env = os.environ.get("IMAT_WORKERS", "").strip()
        count = (job.workers if job is not None else None) or self.s.workers or (int(env) if env in {"1", "2"} else 0)
        return _plural(count, "worker") if count else \
            "workers: automatic, 2 if about 12 GB of memory is free, otherwise 1"

    def start_baseline(self) -> None:
        s = self.s
        if JOBS.busy:
            ui.notify("Another analysis is already running.", type="warning")
            return
        expression, metadata, solver, control = s.expression_path, s.metadata_path, s.solver, s.control_label
        reaction_filter, workers = s.reaction_filter, s.workers
        # The previous run's results stay reachable until this run completes successfully.
        new_step2: dict = {}

        def work(ctx):
            step2 = core.prepare_expression(expression, ctx)
            new_step2.update(step2)
            if ctx.cancel.is_set():
                raise core.Cancelled("The run was cancelled.")
            optional = {"reaction_filter": reaction_filter}
            if workers:
                optional["workers"] = workers
            info = util.call_with_supported(core.run_expression_only, step2, metadata, solver, control, ctx,
                                            **optional)
            info.setdefault("reaction_filter", reaction_filter)
            return info

        def finished(job: Job) -> None:
            s.step2 = dict(new_step2)
            s.baseline = job.result
            s.target_result = s.target_run = None
            s.targets_info = None
            try:
                s.baseline_run = core.load_run(job.result["output"])
            except Exception as exc:  # noqa: BLE001 - step 5 retries and shows the problem
                s.baseline_run = None
                job.error = f"The run finished, but its results could not be read yet: {exc}"
            s.step = 5

        JOBS.start("baseline", f"expression-only analysis, {control} vs {s.case_label}, solver {solver}",
                   work, finished)
        s.step = 4
        self.refresh()

    # ---------------------------------------------------------------- step 5: results

    def step_results(self) -> None:
        s = self.s
        if s.baseline_run is None and s.baseline is not None:
            try:
                s.baseline_run = core.load_run(s.baseline["output"])
            except Exception as exc:  # noqa: BLE001
                note("error", f"The analysis finished, but its results could not be read: {html.escape(str(exc))}"
                     f"<br>Folder: <code>{html.escape(str(s.baseline.get('output')))}</code>",
                     title="Results could not be loaded")
                ui.button("Try again", icon="refresh", on_click=self.refresh).props("outline")
                return
        if s.baseline_run is None:
            note("info", "No results yet. Run the analysis first.")
            return
        job = JOBS.of("baseline")
        if job is not None and job.running:
            note("info", "A new run is in progress (step 4). These are the results of the previous run; they are "
                 "replaced when the new run finishes.", title="Previous results")
        with ui.element("div").classes("panel"):
            views.results_view(s.baseline_run)
        with ui.element("div").classes("panel"):
            with ui.row().classes("items-center justify-between w-full gap-4 flex-wrap"):
                with ui.column().classes("gap-1 min-w-0").style("flex: 1 1 420px"):
                    ui.label("Optional: test the effect of listed genes").classes("t-h2")
                    ui.label(f"Upload a list of {s.case_label or 'case'} sample and gene pairs. Their expression "
                             "is set to 0, iMAT is rerun for the case samples, and the controls stay exactly as "
                             "they are.").classes("t-body")
                with ui.row().classes("gap-2"):
                    ui.button("New analysis", icon="restart_alt", on_click=self.new_analysis).props("flat")
                    ui.button("Add a target list", on_click=lambda: self.go(6)) \
                        .props("unelevated icon-right=arrow_forward").classes("btn-primary")

    def new_analysis(self) -> None:
        if JOBS.busy:
            ui.notify("Wait for the running analysis to finish or cancel it first.", type="warning")
            return
        fresh = Session(folder=self.s.folder, gurobi=self.s.gurobi, solver_choice=self.s.solver_choice,
                        license_path=self.s.license_path, license_status=self.s.license_status,
                        version=self.s.version + 1)
        self.s.__dict__.update(fresh.__dict__)
        self.refresh()

    # ---------------------------------------------------------------- step 6: targets

    def step_targets(self) -> None:
        s = self.s
        job = JOBS.of("target")
        if s.baseline_run is None:
            note("info", "Run the expression-only analysis first; the target stage builds on it.")
            return
        locked = JOBS.busy
        with ui.element("div").classes("panel"):
            ui.label("Target list: set listed case values to 0").classes("t-h2")
            ui.label(f"Each row names one {s.case_label} sample and one gene (Ensembl ID). Those expression "
                     "values become 0 (low), iMAT is solved again for the case samples, and the "
                     f"{s.control_label} vectors are reused unchanged. Then Fisher and reporter-like analyses "
                     "are repeated.").classes("t-body")
            with ui.expansion("Target list format", icon="table_view").classes("w-full"):
                views.example_table(*views.TARGETS_EXAMPLE)
                ui.label("Tab-separated columns sample_id and gene_id; reason is optional. Genes must map to "
                         "Human-GEM; control samples are rejected.").classes("t-small")
            if not locked:
                def demo() -> None:
                    ui.button("Use demo target list", icon="science",
                              on_click=lambda: self.set_targets(DEMO_TARGETS, None)).props("flat dense")
                self.source_row("targets", "Drop a target list here or click to browse", ".tsv,.txt",
                                "low_targets.tsv", extra=demo if s.using_demo else None)
            if s.targets_path is not None:
                self.file_row(s.targets_name, s.targets_path)
            if self.busy_targets:
                busy("Checking the target list…")
            elif s.targets_error:
                note("error", html.escape(s.targets_error), title="This target list cannot be used yet")
            elif s.targets_info:
                problems = s.targets_info.get("problems") or []
                if problems:
                    views.problem_list(problems, "Fix these target-list problems to continue")
                else:
                    samples = s.targets_info.get("samples") or []
                    note("ok", f"{util.fmt_int(s.targets_info.get('pairs'))} sample-gene pairs in "
                         f"{len(samples)} {html.escape(str(s.case_label))} samples: "
                         f"{html.escape(', '.join(map(str, samples[:8])))}{' …' if len(samples) > 8 else ''}.")
            ready = bool(s.targets_info and not s.targets_info.get("problems"))
            if not locked:
                with ui.row().classes("w-full justify-end q-mt-sm"):
                    button = ui.button("Start zeroing analysis" if not job else "Start zeroing again",
                                       icon="play_arrow", on_click=self.start_targets) \
                        .props("unelevated").classes("btn-primary")
                    button.set_enabled(ready)
        if job is not None:
            with ui.element("div").classes("panel"):
                if job.status == "failed":
                    note("error", html.escape(job.error or "Unknown error"),
                         title="The target list needs a fix" if job.error_kind == "input" else "The run stopped")
                elif job.status == "cancelled":
                    note("info", "Zeroing run cancelled. The expression-only results are unchanged.")
                views.RunPanel("target", timer_parent=self.anchor)
        if s.target_run is None and s.target_result is not None:
            try:
                s.target_run = core.load_run(s.target_result["output"])
            except Exception as exc:  # noqa: BLE001
                note("error", f"The zeroing run finished, but its results could not be read: {html.escape(str(exc))}",
                     title="Results could not be loaded")
        if s.target_run is not None:
            with ui.element("div").classes("panel"):
                views.results_view(s.target_run)
        if not JOBS.busy:
            self.nav_row(5, None, "", False)

    async def set_targets(self, path: Path, name: str | None) -> None:
        s = self.s
        if self.busy_targets:  # an older check would overwrite this list's result
            ui.notify("A target list is still being checked. Try again in a moment.", type="warning")
            return
        s.targets_path, s.targets_name, s.targets_info, s.targets_error = path, name, None, None
        self.busy_targets = True
        self.refresh()
        try:
            s.targets_info = await run.io_bound(core.inspect_targets, path, s.step2, s.metadata_path, s.control_label)
        except (core.InputError, OSError, ValueError, KeyError) as exc:
            s.targets_error = _plain_error(exc)
        finally:  # never leave the spinner on after an unexpected error
            self.busy_targets = False
        s.touch()
        self.refresh()

    def start_targets(self) -> None:
        s = self.s
        if JOBS.busy:
            ui.notify("Another analysis is already running.", type="warning")
            return
        step2, metadata, baseline, targets = s.step2, s.metadata_path, s.baseline, s.targets_path
        workers = s.workers
        s.target_result = s.target_run = None

        def work(ctx):
            optional = {"workers": workers} if workers else {}
            return util.call_with_supported(core.run_target_zeroing, step2, metadata, baseline, targets, ctx,
                                            **optional)

        def finished(job: Job) -> None:
            s.target_result = job.result
            try:
                s.target_run = core.load_run(job.result["output"])
            except Exception as exc:  # noqa: BLE001 - step 6 retries and shows the problem
                s.target_run = None
                job.error = f"The run finished, but its results could not be read yet: {exc}"

        JOBS.start("target", f"target zeroing with {targets.name}", work, finished)
        self.refresh()


async def _gurobi_status(license_path: Path | None = None, package: bool = False, what: str = "Gurobi check") -> dict:
    try:
        return await run.io_bound(core.gurobi_status, license_path, probe_gurobi())
    except Exception as exc:  # noqa: BLE001 - shown to the user
        return {"package": package, "license_works": False, "message": f"{what} failed: {exc}"}


def _plural(count: int, word: str) -> str:
    return f"{count} {word}" + ("" if count == 1 else "s")


def _plain_error(exc: Exception) -> str:
    if isinstance(exc, FileNotFoundError):
        return f"File not found: {exc.filename or exc}"
    if isinstance(exc, PermissionError):
        return f"The file cannot be opened (permission denied): {exc.filename or exc}"
    if isinstance(exc, IsADirectoryError):
        return f"That location is a folder, not a file: {exc.filename or exc}"
    return str(exc)


# --------------------------------------------------------------------------- pages

@ui.page("/")
def index() -> None:
    with frame("new"):
        Wizard()


def _run_url(entry: dict) -> str:
    return "/run?path=" + quote(str(entry["path"]))


@ui.page("/history")
def history() -> None:
    with frame("history"):
        page_heading("Results history", "Every analysis saved in the results folder, newest first.")
        with ui.row().classes("items-center gap-3 w-full flex-wrap"):
            ui.label(str(RESULTS_ROOT)).classes("t-path min-w-0").style("flex: 1 1 300px")
            if RESULTS_ROOT.is_dir():
                ui.button("Open results folder", icon="folder_open",
                          on_click=lambda: views._open(RESULTS_ROOT)).props("outline")
        container = ui.column().classes("w-full gap-4")

        async def load() -> None:
            try:
                runs = await run.io_bound(core.list_runs, RESULTS_ROOT)
            except Exception as exc:  # noqa: BLE001
                container.clear()
                with container:
                    note("error", html.escape(str(exc)), title="The results folder could not be read")
                return
            container.clear()
            with container:
                if not runs:
                    with ui.element("div").classes("empty"):
                        ui.icon("inventory_2")
                        ui.label("No analyses yet").classes("t-h3 q-mt-sm")
                        ui.label("Finished and incomplete runs appear here.").classes("t-small")
                        ui.button("Start a new analysis", icon="add", on_click=lambda: ui.navigate.to("/")) \
                            .props("unelevated").classes("btn-primary q-mt-md")
                else:
                    ui.label(_plural(len(runs), "run")).classes("t-small")
                    views.run_list(runs, _run_url)

        with container:
            busy("Reading the results folder…")
        ui.timer(0.01, load, once=True)


def _no_significant_pathways(runs: list[dict]) -> bool:
    values = [(r.get("analysis") or {}).get("reporter_corrected_p_lt_0_05") for r in runs
              if r.get("kind") == "expression_only" and r.get("complete")]
    return bool(values) and all(v == 0 for v in values)


@ui.page("/examples")
async def examples() -> None:
    with frame("examples"):
        page_heading("Example results", "A finished analysis of the bundled demo cohort, so you can see what the "
                     "tool produces before running your own data.")
        note("info", html.escape(EXAMPLE_LABEL) + ". These are not biological or clinical findings.",
             title="Synthetic data")
        try:
            runs = await run.io_bound(core.list_runs, EXAMPLES_ROOT) if EXAMPLES_ROOT.is_dir() else []
        except Exception as exc:  # noqa: BLE001
            note("error", html.escape(str(exc)), title="The example results could not be read")
            return
        if not runs:
            with ui.element("div").classes("empty"):
                ui.icon("folder_off")
                ui.label("No example results in this copy").classes("t-h3 q-mt-sm")
                ui.label("They are expected in this folder:").classes("t-small")
                ui.label(str(EXAMPLES_ROOT)).classes("t-path")
                ui.label("You can create your own with New analysis and the demo data.").classes("t-small")
                ui.button("Run the demo yourself", icon="science", on_click=lambda: ui.navigate.to("/")) \
                    .props("outline").classes("q-mt-md")
        else:
            views.run_list(runs, lambda e: _run_url(e) + "&example=1")
            if _no_significant_pathways(runs):
                await views.illustrative_panel()


@ui.page("/run")
async def run_page(path: str = "", example: int = 0) -> None:
    with frame("examples" if example else "history"):
        target = Path(path)
        back = "/examples" if example else "/history"
        ui.link("← Back to " + ("example results" if example else "results history"), back).classes("t-small")
        if not path or not util.is_within(target, RESULTS_ROOT, EXAMPLES_ROOT) or not target.is_dir():
            note("error", "This run folder does not exist or is outside the results folders.",
                 title="Run not found")
            return
        if example:
            note("info", html.escape(EXAMPLE_LABEL) + ".", title="Synthetic data")
        try:
            entry = await run.io_bound(core.load_run, target)
        except Exception as exc:  # noqa: BLE001
            note("error", html.escape(str(exc)), title="This run could not be read")
            return
        if JOBS.busy and entry.get("status") == "running":
            note("info", "This run is still in progress. Follow it under New analysis.")
        illustrate = bool(example) and _no_significant_pathways([entry])
        with ui.element("div").classes("panel"):
            views.results_view(entry, example=illustrate)
        if not example and _can_continue(entry):
            with ui.element("div").classes("panel"):
                with ui.row().classes("items-center justify-between w-full gap-4 flex-wrap"):
                    with ui.column().classes("gap-1 min-w-0").style("flex: 1 1 420px"):
                        ui.label("Optional: test the effect of listed genes on this run").classes("t-h2")
                        ui.label("Continue in New analysis with this run as the expression-only baseline. "
                                 "The current wizard inputs are replaced.").classes("t-body")
                    ui.button("Use this run for a target list", on_click=lambda: _continue_from(entry)) \
                        .props("unelevated icon-right=arrow_forward").classes("btn-primary")
        if illustrate:
            await views.illustrative_panel()


def _can_continue(entry: dict) -> bool:
    step2 = entry.get("step2")
    return (entry.get("kind") == "expression_only" and bool(entry.get("complete")) and isinstance(step2, dict)
            and bool(step2.get("mapped_file")) and bool(entry.get("metadata_path"))
            and Path(entry["metadata_path"]).is_file() and Path(step2["mapped_file"]).is_file())


def _continue_from(entry: dict) -> None:
    """Load a finished expression-only run from history as the wizard's baseline (for step 6)."""
    if JOBS.busy:
        ui.notify("Wait for the running analysis to finish or cancel it first.", type="warning")
        return
    control, case = str(entry.get("control_label")), str(entry.get("case_label"))
    analysis = entry.get("analysis") or {}
    metadata = Path(entry["metadata_path"])
    fresh = Session(folder=SESSION.folder, gurobi=SESSION.gurobi, version=SESSION.version + 1)
    fresh.metadata_path, fresh.control_label = metadata, control
    fresh.metadata_info = {"labels": [control, case], "problems": [],
                           "counts": {control: analysis.get("control_samples"), case: analysis.get("case_samples")}}
    fresh.step2 = {key: (Path(value) if isinstance(value, str) else value) for key, value in entry["step2"].items()}
    fresh.solver_choice = {"GUROBI": "GUROBI", "GLPK": "GLPK", "MOCK": "MOCK"}.get(str(entry.get("solver")), "GLPK")
    fresh.reaction_filter = views.reaction_filter(entry)
    fresh.baseline = {"output": Path(entry["path"]), "path": Path(entry["path"]), "solver": entry.get("solver"),
                      "control_label": control, "case_label": case, "reaction_filter": fresh.reaction_filter}
    fresh.baseline_run = core.load_run(entry["path"])
    fresh.using_demo = metadata.parent.resolve() == DEMO_METADATA.parent.resolve()
    fresh.step = fresh.furthest = 6
    fresh.source_run = Path(entry["path"]).name
    SESSION.__dict__.update(fresh.__dict__)
    ui.navigate.to("/")


@ui.page("/help")
def help_page() -> None:
    with frame("help"):
        page_heading("Help", "What the tool does, what it needs, and how to read the results.")
        with ui.element("div").classes("panel help"):
            ui.html("""
<h3 style="margin-top:0">What the tool does</h3>
<p>The tool turns gene expression into metabolic reaction activity with the genome-scale model Human-GEM 1.12.0
(bundled, checksum-verified). COBAMP scores the gene-reaction rules, and TROPPO iMAT solves one problem per
sample to decide which of the 13,070 reactions are active. The tool then compares your case group with your
control group reaction by reaction (two-sided Fisher exact test with Benjamini-Hochberg correction), aggregates
the evidence per subsystem with a reporter-like method (1,000 permutations), and draws three plots.</p>
<p>Optionally you can list case sample and gene pairs. Those expression values are set to 0, iMAT is solved again
for the case samples only, the control results are reused unchanged, and the statistics are repeated.</p>
<h3>What you need</h3>
<ul>
<li>A gene-expression matrix: tab-separated <code>.tsv</code> or <code>.tsv.gz</code>, genes in rows, samples in
columns, with <code>gene_id</code> (Ensembl) and <code>biotype</code> columns. Only <code>protein_coding</code>
rows are used.</li>
<li>Sample metadata: tab-separated with exactly <code>sample_id</code> and <code>group</code>. One control group
and one case group. The case label can be any name, for example Parkinson; "ad" is only the demo's label.</li>
<li>Optional: a target list with <code>sample_id</code>, <code>gene_id</code> and an optional
<code>reason</code>.</li>
</ul>
""", sanitize=False)
            with ui.expansion("File format examples", icon="table_view").classes("w-full"):
                views.format_examples()
            ui.html(f"""
<h3>Solver</h3>
<p><b>Gurobi is strongly recommended.</b> It solves the full Human-GEM iMAT problem quickly and was used to verify
this tool; free academic licenses are available from Gurobi. If no license is found you can point to a
<code>gurobi.lic</code> file; it stays where it is and only its location is used.</p>
<p>{html.escape(GLPK_WARNING)}</p>
<h3>Altered reaction selection</h3>
<p>The reporter-like pathway analysis starts from the reactions that differ between the groups. By default
(<b>recommended</b>) these are reactions with a raw Fisher p &lt; 0.05, exactly as in the original tool. You can
instead use BH-adjusted Fisher p &lt; 0.05, but this is <b>not recommended</b>: BH correction across ~13,000
reactions is very conservative, and with small cohorts it often leaves no altered reactions for the pathway
analysis. Each run records which selection it used.</p>
<h3>Reading the results</h3>
<ul>
<li><b>Active reactions</b>: how many reactions iMAT switched on per sample, by group.</li>
<li><b>Fisher</b>: for each reaction, whether it is active in more case than control samples (or fewer).
Raw p-values and BH-adjusted p-values are both reported.</li>
<li><b>Reporter-like pathways</b>: subsystems whose reactions together differ more than chance.</li>
<li>All files are written under <code>{html.escape(str(RESULTS_ROOT))}</code>: one folder per run with
<code>summary.txt</code>, <code>analysis_summary.tsv</code>, tables and plots. Uploaded files are copied into its
<code>uploads/</code> folder; your original files are never changed.</li>
</ul>
<h3>Important notes</h3>
<ul>
<li>The bundled demo cohorts and example results are <b>synthetic</b>. They test the software and are not
biological or clinical findings. This tool is for research, not for clinical decisions.</li>
<li>Fisher's test needs enough samples per group. With 1 control and 1 case sample the smallest possible p-value
is 1, so nothing can reach p &lt; 0.05. With 4 versus 4 the smallest possible p-value is about 0.029.</li>
<li>Each finished sample is saved as a checkpoint. A cancelled or interrupted run can be started again and reuses
finished samples with the same inputs.</li>
<li>One analysis runs at a time. Other browser tabs show its progress.</li>
</ul>
""", sanitize=False)
