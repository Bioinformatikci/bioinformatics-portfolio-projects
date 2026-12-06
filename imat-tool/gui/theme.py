"""Visual system: colour tokens, type scale and component styles (all offline, no CDN)."""
from __future__ import annotations

from nicegui import ui

# Petrol teal and burnt orange come from the tool's own matplotlib plots, so the
# interface and the figures read as one system. Orange is reserved for the case group.
PRIMARY = "#2F7181"
CASE = "#C4683D"

CSS = r"""
:root {
  --paper: #F3F6F7;
  --surface: #FFFFFF;
  --sunken: #EAF0F2;
  --ink: #142836;
  --ink-2: #3C5261;
  --muted: #5E717D;
  --rule: #D3DDE2;
  --rule-strong: #B7C6CD;
  --primary: #2F7181;
  --primary-strong: #205867;
  --primary-tint: #E2EFF1;
  --control: #2F7181;
  --case: #C4683D;
  --warn-ink: #7A4D00;
  --warn-bg: #FBF0D9;
  --warn-rule: #E3B95E;
  --err-ink: #9B2226;
  --err-bg: #FBE8E8;
  --err-rule: #E09A9C;
  --ok-ink: #2D6A3E;
  --ok-bg: #E4F2E7;
  --console-bg: #0F202A;
  --console-ink: #CFE2E8;
  --sans: "Inter", "Adwaita Sans", "Segoe UI Variable Text", "Segoe UI", -apple-system, "SF Pro Text",
          "Helvetica Neue", "Roboto", "Noto Sans", "DejaVu Sans", sans-serif;
  --mono: "JetBrains Mono", "Cascadia Mono", "Adwaita Mono", "Hack", "SF Mono", "Consolas",
          "DejaVu Sans Mono", monospace;
}
body.body--dark {
  --paper: #0E171D;
  --surface: #15222A;
  --sunken: #1B2B34;
  --ink: #E2ECF0;
  --ink-2: #BCCBD2;
  --muted: #8FA3AE;
  --rule: #263943;
  --rule-strong: #36505C;
  --primary: #6DB2C2;
  --primary-strong: #93C9D5;
  --primary-tint: #19343C;
  --control: #6DB2C2;
  --case: #E08A5E;
  --warn-ink: #F1CC85;
  --warn-bg: #2E2614;
  --warn-rule: #7D6227;
  --err-ink: #F4A6A8;
  --err-bg: #331A1C;
  --err-rule: #7A3235;
  --ok-ink: #9FD8AE;
  --ok-bg: #16301E;
  --console-bg: #091116;
}

html, body { background: var(--paper) !important; }
body {
  font-family: var(--sans); color: var(--ink); font-size: 15px; line-height: 1.5;
  -webkit-font-smoothing: antialiased;
}
.q-page-container, .nicegui-content { background: var(--paper); }
.nicegui-content { padding: 0; }
a { color: var(--primary); }
:focus-visible { outline: 2px solid var(--primary); outline-offset: 2px; }

/* ---------- type scale (1.2 minor third on 15px) ---------- */
.t-title  { font-size: 26px; line-height: 1.2; font-weight: 650; letter-spacing: -0.015em; color: var(--ink); margin: 0; }
.t-h2     { font-size: 18px; line-height: 1.3; font-weight: 620; letter-spacing: -0.005em; color: var(--ink); margin: 0; }
.t-h3     { font-size: 15px; line-height: 1.35; font-weight: 620; color: var(--ink); margin: 0; }
.t-body   { font-size: 15px; color: var(--ink-2); max-width: 72ch; }
.t-small  { font-size: 13px; color: var(--muted); }
.t-mono   { font-family: var(--mono); font-size: 12.5px; }
.t-path   { font-family: var(--mono); font-size: 12.5px; color: var(--ink-2); overflow-wrap: anywhere; }
.t-lead   { font-size: 16px; color: var(--ink-2); max-width: 68ch; }

/* ---------- shell ---------- */
.app-header { background: var(--surface) !important; color: var(--ink) !important;
  border-bottom: 1px solid var(--rule); box-shadow: none !important; }
.app-header .q-toolbar { min-height: 56px; padding: 0 16px; gap: 10px; }
.brand-name { font-weight: 680; font-size: 16px; letter-spacing: -0.01em; color: var(--ink); white-space: nowrap; }
.brand-sub { font-size: 13px; color: var(--muted); white-space: nowrap; }
.app-drawer { background: var(--paper) !important; border-right: 1px solid var(--rule); }
.nav-link { display: flex; align-items: center; gap: 12px; padding: 9px 14px 9px 13px; margin: 2px 10px;
  border-radius: 8px; color: var(--ink-2); text-decoration: none; font-weight: 520; font-size: 14.5px;
  border-left: 3px solid transparent; }
.nav-link:hover { background: var(--sunken); color: var(--ink); }
.nav-link.active { background: var(--primary-tint); color: var(--primary-strong); border-left-color: var(--primary); }
.nav-link .q-icon { font-size: 20px; }
.nav-foot { padding: 14px 24px; font-size: 12.5px; color: var(--muted); line-height: 1.45; }
.page { width: 100%; max-width: 1080px; margin: 0 auto; padding: 28px 28px 64px; }
@media (max-width: 700px) { .page { padding: 18px 16px 48px; } }

/* ---------- surfaces ---------- */
.panel { background: var(--surface); border: 1px solid var(--rule); border-radius: 12px; padding: 22px 24px; width: 100%; }
.panel-tight { padding: 16px 18px; }
.rule-top { border-top: 1px solid var(--rule); padding-top: 16px; }

/* ---------- pathway stepper: steps drawn as metabolites joined by reaction arrows ---------- */
.pathway { display: flex; align-items: flex-start; width: 100%; padding: 4px 0 2px; }
.pw-step { display: flex; flex-direction: column; align-items: center; gap: 7px; min-width: 64px;
  cursor: default; background: none; border: 0; padding: 0; color: inherit; font: inherit; }
.pw-step.can { cursor: pointer; }
.pw-step:disabled { opacity: 1; }
.pw-node { width: 30px; height: 30px; border-radius: 50%; display: grid; place-items: center;
  font-size: 13px; font-weight: 650; border: 2px solid var(--rule-strong); color: var(--muted);
  background: var(--surface); transition: background .2s, border-color .2s; }
.pw-step.done .pw-node { background: var(--primary); border-color: var(--primary); color: #fff; }
body.body--dark .pw-step.done .pw-node { color: #0E171D; }
.pw-step.current .pw-node { border-color: var(--primary); color: var(--primary-strong);
  box-shadow: 0 0 0 4px var(--primary-tint); border-width: 2.5px; }
.pw-step.optional .pw-node { border-style: dashed; }
.pw-step.can:hover .pw-node { border-color: var(--primary); }
.pw-label { font-size: 13px; color: var(--muted); font-weight: 540; white-space: nowrap; }
.pw-step.current .pw-label { color: var(--ink); font-weight: 640; }
.pw-step.done .pw-label { color: var(--ink-2); }
.pw-from { font-size: 11.5px; color: var(--primary-strong); background: var(--primary-tint); border-radius: 999px;
  padding: 0 7px; margin-top: -4px; white-space: nowrap; }
@media (max-width: 760px) { .pw-from { display: none; } }
.pw-edge { flex: 1; height: 30px; position: relative; min-width: 18px; }
.pw-edge::before { content: ""; position: absolute; left: 4px; right: 9px; top: 14px; height: 2px; background: var(--rule-strong); }
.pw-edge::after { content: ""; position: absolute; right: 4px; top: 10px; border: 5px solid transparent;
  border-left: 7px solid var(--rule-strong); border-right: 0; }
.pw-edge.done::before { background: var(--primary); }
.pw-edge.done::after { border-left-color: var(--primary); }
.pw-edge.optional::before { background: repeating-linear-gradient(90deg, var(--rule-strong) 0 5px, transparent 5px 9px); }
@media (max-width: 760px) { .pw-step:not(.current) .pw-label { display: none; } .pw-step { min-width: 34px; } }

/* run stages reuse the pathway look at a smaller size */
.stages { margin-top: 6px; display: flex; align-items: center; flex-wrap: wrap; gap: 0; }
.stg { display: flex; align-items: center; gap: 7px; font-size: 13px; color: var(--muted); white-space: nowrap; }
.stg-dot { width: 12px; height: 12px; border-radius: 50%; border: 2px solid var(--rule-strong); background: var(--surface); }
.stg.done .stg-dot { background: var(--primary); border-color: var(--primary); }
.stg.active { color: var(--ink); font-weight: 620; }
.stg.active .stg-dot { border-color: var(--primary); box-shadow: 0 0 0 3px var(--primary-tint); animation: pulse 1.6s ease-in-out infinite; }
.stg.failed .stg-dot { border-color: var(--err-ink); background: var(--err-bg); }
.stg-sep { width: 22px; height: 2px; background: var(--rule-strong); margin: 0 8px; }
.stg-sep.done { background: var(--primary); }
@keyframes pulse { 50% { box-shadow: 0 0 0 6px transparent; } }
@media (prefers-reduced-motion: reduce) { .stg.active .stg-dot { animation: none; } * { transition: none !important; } }

/* ---------- readout: key numbers as an instrument strip ---------- */
.readout { display: grid; grid-template-columns: repeat(auto-fit, minmax(150px, 1fr)); width: 100%;
  border: 1px solid var(--rule); border-radius: 12px; background: var(--surface); overflow: hidden; }
.readout-cell { padding: 16px 18px 14px; border-right: 1px solid var(--rule); border-bottom: 1px solid var(--rule); margin: 0 -1px -1px 0; }
.readout-num { font-variant-numeric: tabular-nums; font-size: 28px; line-height: 1.1; font-weight: 650; letter-spacing: -0.02em; color: var(--ink); }
.readout-num.accent { color: var(--primary-strong); }
.readout-label { font-size: 13px; color: var(--muted); margin-top: 4px; line-height: 1.35; }

/* ---------- callouts ---------- */
.note { border-radius: 8px; padding: 12px 14px 12px 14px; border-left: 3px solid; width: 100%; font-size: 14px; line-height: 1.5; }
.note .q-icon { font-size: 20px; margin-top: 1px; }
.note-info { background: var(--primary-tint); border-color: var(--primary); color: var(--ink); }
.note-warn { background: var(--warn-bg); border-color: var(--warn-rule); color: var(--warn-ink); }
.note-error { background: var(--err-bg); border-color: var(--err-rule); color: var(--err-ink); }
.note-ok { background: var(--ok-bg); border-color: var(--ok-ink); color: var(--ok-ink); }
.note b { font-weight: 650; }

/* ---------- inputs and buttons ---------- */
body.body--dark .text-primary { color: var(--primary) !important; }
body.body--dark .q-tab--active, body.body--dark .q-tab__indicator { color: var(--primary) !important; }
body.body--dark .q-btn--outline, body.body--dark .q-btn--flat:not(.btn-quiet) { color: var(--primary-strong) !important; }
body.body--dark .q-tab--active .q-tab__label, body.body--dark .q-tab--active .q-icon { color: var(--primary-strong) !important; }
.q-btn { text-transform: none; letter-spacing: 0; font-weight: 600; border-radius: 8px; }
.q-btn.btn-primary { background: var(--primary) !important; color: #fff !important; }
body.body--dark .q-btn.btn-primary { color: #0E171D !important; }
.q-btn.btn-quiet { color: var(--ink-2) !important; }
.q-btn.btn-danger { color: var(--err-ink) !important; }
.q-field--outlined .q-field__control { border-radius: 8px; }
.q-field__native, .q-field__input { color: var(--ink) !important; }
.dropzone .q-uploader { width: 100%; box-shadow: none; border: 1.5px dashed var(--rule-strong); border-radius: 10px;
  background: var(--sunken); color: var(--ink-2); }
.dropzone .q-uploader__header { background: transparent !important; color: var(--ink-2) !important; position: relative; cursor: pointer; }
.dropzone .q-uploader__header-content { padding: 18px 16px !important; flex-direction: row-reverse; justify-content: flex-end; gap: 12px; }
.dropzone .q-uploader__header .q-btn { position: static; }
.dropzone .q-uploader__header .q-btn .q-icon { font-size: 26px; color: var(--primary); }
.dropzone .q-uploader__header:hover { background: var(--primary-tint) !important; }
.dropzone .q-uploader__subtitle { display: none; }
.dropzone .q-uploader__spinner { color: var(--primary); }
.dropzone .q-uploader__list { min-height: 0; padding: 0 8px 4px; }
.dropzone .q-uploader__title { font-weight: 600; font-size: 14px; }
.file-chip { display: inline-flex; align-items: center; gap: 6px; padding: 3px 10px 3px 8px; border-radius: 999px;
  background: var(--primary-tint); color: var(--primary-strong); font-size: 13px; font-weight: 560; max-width: 100%; }
.file-chip span { overflow-wrap: anywhere; }

/* choice cards (solver) */
.choice { border: 1.5px solid var(--rule); border-radius: 10px; padding: 14px 16px; cursor: pointer; width: 100%;
  background: var(--surface); transition: border-color .15s; }
.choice:hover { border-color: var(--rule-strong); }
.choice.selected { border-color: var(--primary); background: var(--primary-tint); }
.choice.disabled { opacity: .55; cursor: not-allowed; }
.radio-dot { width: 16px; height: 16px; border-radius: 50%; border: 2px solid var(--rule-strong); flex: none; margin-top: 3px; }
.choice.selected .radio-dot { border-color: var(--primary); box-shadow: inset 0 0 0 3px var(--surface); background: var(--primary); }

/* group swatches */
.swatch { width: 10px; height: 10px; border-radius: 50%; display: inline-block; flex: none; }
.sw-control { background: var(--control); }
.sw-case { background: var(--case); }
.group-card { border: 1px solid var(--rule); border-radius: 10px; padding: 14px 16px; flex: 1 1 220px; min-width: 0; background: var(--surface); }
.group-count { font-size: 30px; font-weight: 650; letter-spacing: -0.02em; line-height: 1.1; }
.group-name { font-size: 15px; font-weight: 620; overflow-wrap: anywhere; }

/* tags */
.tag { display: inline-flex; align-items: center; gap: 5px; padding: 1px 9px; border-radius: 999px; font-size: 12.5px;
  font-weight: 600; border: 1px solid var(--rule); color: var(--ink-2); background: var(--surface); white-space: nowrap; }
.tag-ok { color: var(--ok-ink); border-color: transparent; background: var(--ok-bg); }
.tag-warn { color: var(--warn-ink); border-color: transparent; background: var(--warn-bg); }
.tag-err { color: var(--err-ink); border-color: transparent; background: var(--err-bg); }
.tag-run { color: var(--primary-strong); border-color: transparent; background: var(--primary-tint); }

/* ---------- console ---------- */
.console { background: var(--console-bg) !important; color: var(--console-ink); font-family: var(--mono); font-size: 12.5px;
  line-height: 1.55; border-radius: 10px; padding: 12px 14px; height: 300px; width: 100%; border: 1px solid var(--rule); }
.console, .console * { white-space: pre-wrap !important; overflow-wrap: anywhere; }

/* ---------- tables ---------- */
.data-table { width: 100%; border: 1px solid var(--rule); border-radius: 10px; box-shadow: none; background: var(--surface); }
.data-table thead tr th { font-weight: 620; font-size: 12.5px; color: var(--ink-2); background: var(--sunken); white-space: nowrap; }
.data-table tbody td { font-size: 13.5px; font-variant-numeric: tabular-nums; color: var(--ink); }
.data-table .q-table__bottom { font-size: 12.5px; color: var(--muted); }
.fit-table thead tr th { white-space: normal; line-height: 1.25; vertical-align: bottom; }
.fit-table td, .fit-table th { padding-left: 10px !important; padding-right: 10px !important; }
.empty-fig { border: 1.5px dashed var(--rule-strong); border-radius: 10px; padding: 22px 20px; display: flex;
  flex-direction: column; gap: 6px; align-items: flex-start; justify-content: center; align-self: start; }
.empty-fig .q-icon { font-size: 26px; color: var(--muted); }
.data-table.q-table--dark { background: var(--surface); }
.preview-table .q-table td, .preview-table .q-table th { font-family: var(--mono); font-size: 12.5px; }

/* figures */
.figgrid { display: grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 400px), 1fr)); gap: 18px 20px; }
.figgrid > * { max-width: 760px; }
/* an odd last figure stays one column wide so all figures share one scale */
.figure { border: 1px solid var(--rule); border-radius: 10px; background: #fff; overflow: hidden; cursor: zoom-in; width: 100%; }
.figure img { display: block; }
.fig-caption { font-size: 13px; color: var(--muted); margin-top: 6px; }

.illustration { border: 2px dashed var(--err-rule); }

/* run list */
.run-row { display: grid; grid-template-columns: minmax(0, 1.4fr) minmax(0, 1fr) auto; gap: 14px; align-items: center;
  padding: 14px 18px; border-bottom: 1px solid var(--rule); }
.run-row:last-child { border-bottom: 0; }
.run-row:hover { background: var(--sunken); }
@media (max-width: 760px) { .run-row { grid-template-columns: 1fr; gap: 6px; } }

.empty { border: 1.5px dashed var(--rule-strong); border-radius: 12px; padding: 36px 24px; text-align: center; width: 100%; }
.empty .q-icon { font-size: 36px; color: var(--muted); }

.kv { display: grid; grid-template-columns: max-content minmax(0, 1fr); gap: 6px 18px; font-size: 14px; width: 100%; }
.kv dt { color: var(--muted); }
.kv dd { margin: 0; color: var(--ink); overflow-wrap: anywhere; }

.q-expansion-item .q-item { padding-left: 0; }
.q-linear-progress { border-radius: 99px; }
.example-table { border-collapse: collapse; font-family: var(--mono); font-size: 12.5px; margin: 6px 0 4px; display: block; overflow-x: auto; max-width: 100%; }
.example-table th, .example-table td { border-bottom: 1px solid var(--rule); padding: 4px 14px 4px 0; text-align: left; white-space: nowrap; }
.example-table th { color: var(--ink-2); font-weight: 650; }
.help h3 { font-size: 17px; font-weight: 640; margin: 26px 0 6px; color: var(--ink); }
.help p, .help li { color: var(--ink-2); max-width: 74ch; font-size: 15px; }
.help ul { padding-left: 22px; margin: 6px 0 10px; list-style: disc; }
.help p { margin: 0 0 10px; }
.help li { margin: 3px 0; }
.help code { font-family: var(--mono); font-size: 13px; background: var(--sunken); padding: 1px 5px; border-radius: 4px; }
"""

LOGO = """<svg width="26" height="26" viewBox="0 0 26 26" aria-hidden="true">
<line x1="6" y1="7" x2="19" y2="6" stroke="#2F7181" stroke-width="2"/>
<line x1="6" y1="7" x2="11" y2="19" stroke="#2F7181" stroke-width="2"/>
<line x1="19" y1="6" x2="11" y2="19" stroke="#C4683D" stroke-width="2" stroke-dasharray="2.5 2"/>
<circle cx="6" cy="7" r="3.6" fill="#2F7181"/><circle cx="19" cy="6" r="3.1" fill="#2F7181"/>
<circle cx="11" cy="19" r="4.2" fill="#C4683D"/></svg>"""


def apply() -> None:
    ui.add_css(CSS)
    ui.colors(primary=PRIMARY, secondary="#3C5261", accent=CASE, positive="#2D6A3E",
              negative="#9B2226", warning="#B07A10", info=PRIMARY, dark="#15222A", dark_page="#0E171D")
