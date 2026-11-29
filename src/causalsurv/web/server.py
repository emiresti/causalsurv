"""Zero-dependency HTTP server and pure socket-free API router for CausalSurv (local & Pyodide)."""

from __future__ import annotations

import json
import mimetypes
import webbrowser
from dataclasses import asdict
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Dict, List, Tuple

from ..adaptive import run_adaptive_trial_simulation
from ..causal import run_causal_iptw_audit
from ..datasets import CLINICAL_PRESETS, PatientRecord, parse_survival_csv
from ..forensics import FORENSIC_PANELS, run_forensics_audit
from ..survival import run_survival_analysis

STATIC_DIR = Path(__file__).parent / "static"


def get_metadata_payload() -> Dict[str, Any]:
    return {
        "presets": [
            {
                "id": p.id,
                "name": p.name,
                "study_type": p.study_type,
                "desc_en": p.desc_en,
                "desc_tr": p.desc_tr,
                "n_patients": len(p.records),
                "true_causal_hr": p.true_causal_hr,
            }
            for p in CLINICAL_PRESETS.values()
        ],
        "forensic_panels": [
            {"id": k, "name": v[0]} for k, v in FORENSIC_PANELS.items()
        ],
    }


def _resolve_cohort(payload: Dict[str, Any]) -> Tuple[str, List[PatientRecord]]:
    csv_text = payload.get("csv_text")
    if csv_text and str(csv_text).strip():
        return parse_survival_csv(str(csv_text))
    pid = str(payload.get("preset", "oncology_confounded"))
    if pid not in CLINICAL_PRESETS:
        raise ValueError(f"Unknown clinical preset '{pid}'.")
    p = CLINICAL_PRESETS[pid]
    return p.name, p.records


def handle_api_post(path: str, payload: Dict[str, Any]) -> Tuple[int, Dict[str, Any]]:
    """Pure socket-free POST router (works identically in local HTTP server & Pyodide)."""
    try:
        if path == "/api/cohort":
            name, records = _resolve_cohort(payload)
            tau = float(payload["tau"]) if payload.get("tau") else None
            surv = run_survival_analysis(records, dataset_name=name, tau=tau)
            causal = run_causal_iptw_audit(records, dataset_name=name, tau=tau)
            return HTTPStatus.OK, {
                "survival": asdict(surv),
                "causal": asdict(causal),
            }

        if path == "/api/adaptive":
            rep = run_adaptive_trial_simulation(
                p_control=float(payload.get("p_control", 0.32)),
                p_treat=float(payload.get("p_treat", 0.52)),
                max_n=int(payload.get("max_n", 240)),
                n_looks=int(payload.get("n_looks", 5)),
                mode=str(payload.get("mode", "bayesian_rar")),
                efficacy_prob=float(payload.get("efficacy_prob", 0.96)),
                futility_prob=float(payload.get("futility_prob", 0.12)),
                n_simulations=int(payload.get("n_simulations", 250)),
            )
            return HTTPStatus.OK, {"adaptive": asdict(rep)}

        if path == "/api/forensics":
            custom = None
            raw_p = payload.get("custom_pvalues")
            if isinstance(raw_p, list) and raw_p:
                custom = [(str(item[0]), float(item[1])) for item in raw_p]
            rep = run_forensics_audit(
                panel_id=str(payload.get("panel", "genuine_oncology")),
                custom_pvalues=custom,
                alpha=float(payload.get("alpha", 0.05)),
                power=float(payload.get("power", 0.80)),
                event_rate=float(payload.get("event_rate", 0.60)),
            )
            return HTTPStatus.OK, {"forensics": asdict(rep)}

        return HTTPStatus.NOT_FOUND, {"error": f"Unknown API endpoint: {path}"}
    except (ValueError, KeyError) as exc:
        return HTTPStatus.BAD_REQUEST, {"error": str(exc)}
    except Exception as exc:  # pragma: no cover
        return HTTPStatus.INTERNAL_SERVER_ERROR, {"error": str(exc)}


def _send_json(handler: BaseHTTPRequestHandler, status: int, payload: Any) -> None:
    body = json.dumps(payload, ensure_ascii=False).encode("utf-8")
    handler.send_response(status)
    handler.send_header("Content-Type", "application/json; charset=utf-8")
    handler.send_header("Content-Length", str(len(body)))
    handler.send_header("Cache-Control", "no-store")
    handler.end_headers()
    handler.wfile.write(body)


class CausalSurvHandler(BaseHTTPRequestHandler):
    def log_message(self, format: str, *args: Any) -> None:
        return

    def do_GET(self) -> None:
        clean = self.path.split("?", 1)[0]
        if clean == "/api/meta":
            _send_json(self, HTTPStatus.OK, get_metadata_payload())
            return

        rel = "index.html" if clean in ("/", "") else clean.lstrip("/")
        target = (STATIC_DIR / rel).resolve()
        if not str(target).startswith(str(STATIC_DIR.resolve())) or not target.is_file():
            self.send_error(HTTPStatus.NOT_FOUND, "Not found")
            return
        mime, _ = mimetypes.guess_type(str(target))
        content = target.read_bytes()
        self.send_response(HTTPStatus.OK)
        self.send_header("Content-Type", f"{mime or 'application/octet-stream'}; charset=utf-8")
        self.send_header("Content-Length", str(len(content)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(content)

    def do_POST(self) -> None:
        clean = self.path.split("?", 1)[0]
        length = int(self.headers.get("Content-Length", "0"))
        raw = self.rfile.read(length) if length > 0 else b"{}"
        try:
            payload = json.loads(raw.decode("utf-8"))
        except json.JSONDecodeError:
            _send_json(self, HTTPStatus.BAD_REQUEST, {"error": "Invalid JSON body."})
            return
        status, resp = handle_api_post(clean, payload)
        _send_json(self, status, resp)


def run_server(host: str = "127.0.0.1", port: int = 8790, open_browser: bool = False) -> None:
    server = ThreadingHTTPServer((host, port), CausalSurvHandler)
    url = f"http://{host}:{port}"
    print(f"CausalSurv Biostatistics Studio running at {url}")
    print("Press Ctrl+C to stop.")
    if open_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down CausalSurv server.")
    finally:
        server.server_close()
