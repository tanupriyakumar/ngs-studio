"""cDNA Display Studio web server. Runs inside its own Slurm job on a compute node (never a login node).

    python -m studio.server --session-file ~/.cdna-studio/session_<jobid>.txt

Security (PRD, non-functional requirements):
  * every request must carry the random per-session token; it is exchanged for a cookie on first load
  * the token is never written to logs (access logging is off, and the URL is redirected to drop it)
  * a random free port per session
  * no outside calls, no CDN: all frontend files are served from studio/static
"""
import argparse
import getpass
import os
import secrets
import socket
import subprocess
import time

from fastapi import FastAPI, Request
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse, PlainTextResponse, RedirectResponse
from fastapi.staticfiles import StaticFiles

from ngsflow import guard
from studio import wizard as wz

HERE = os.path.dirname(os.path.abspath(__file__))
COOKIE = "cdna_studio"
FORBIDDEN = ("This page belongs to someone's cDNA Display Studio session.\n"
             "Open the full link that the ngs-studio command printed for you (it ends in ?token=...).")


def _seconds_left(job_id):
    """Time left in this session's job, from squeue (%L = days-hh:mm:ss). None if unknown."""
    try:
        out = subprocess.run(["squeue", "-h", "-j", str(job_id), "-o", "%L"], stdout=subprocess.PIPE,
                             stderr=subprocess.DEVNULL, text=True, timeout=15).stdout.strip()
        days, _, rest = out.rpartition("-")
        parts = [int(x) for x in rest.split(":")]
        while len(parts) < 3:
            parts = [0] + parts
        return (int(days) if days else 0) * 86400 + parts[0] * 3600 + parts[1] * 60 + parts[2]
    except Exception:
        return None


def create_app(token, job_id=None, account=None):
    app = FastAPI(title="cDNA Display Studio", docs_url=None, redoc_url=None, openapi_url=None)
    state = {"left": None, "checked": 0.0}

    @app.middleware("http")
    async def require_token(request: Request, call_next):
        given = request.query_params.get("token")
        if given is not None:
            if not secrets.compare_digest(given, token):
                return PlainTextResponse(FORBIDDEN, status_code=403)
            # first load: swap the token for a cookie and drop it from the address bar
            resp = RedirectResponse(url=request.url.path, status_code=303)
            resp.set_cookie(COOKIE, token, httponly=True, samesite="strict")
            return resp
        if not secrets.compare_digest(request.cookies.get(COOKIE, ""), token):
            return PlainTextResponse(FORBIDDEN, status_code=403)
        if request.method not in ("GET", "HEAD") and request.headers.get("x-ngs-studio") != "1":
            return PlainTextResponse("Forbidden.", status_code=403)     # blocks cross-site form posts
        resp = await call_next(request)
        resp.headers["Cache-Control"] = "no-store"
        return resp

    @app.get("/")
    def index():
        return FileResponse(os.path.join(HERE, "static", "index.html"))

    @app.get("/api/session")
    def session():
        now = time.time()
        if job_id and now - state["checked"] > 30:           # ask the scheduler at most twice a minute
            state["left"], state["checked"] = _seconds_left(job_id), now
        left = state["left"]
        if left is not None:
            left = max(0, int(left - (now - state["checked"])))
        return {"user": getpass.getuser(), "node": socket.gethostname(), "job_id": job_id, "account": account,
                "seconds_left": left, "warn": left is not None and left <= 15 * 60}

    @app.post("/api/stop")
    def stop():
        """End the GUI session only. Pipeline jobs are separate jobs and keep running."""
        if not job_id:
            return JSONResponse({"ok": False, "message": "This session is not running under the scheduler."}, status_code=400)
        subprocess.Popen(["scancel", str(job_id)])
        return {"ok": True, "message": "The session is closing. Your analysis jobs keep running."}

    # ---------------------------------------------------------------- wizard API
    # One endpoint per action keeps the page simple:  POST /api/do/<action>  with a JSON body.
    # Project actions carry {"dir": <project folder>} and answer with the refreshed project.
    GLOBAL = {
        "projects": lambda b: {"projects": wz.projects(), "base": wz.base_dir(), "accounts": wz.slurm.accounts(),
                               "account": account or "", "stages": wz.stages()},
        "create": lambda b: wz.public(wz.create(b.get("name"), b.get("account") or account)),
        "set_base": lambda b: {"base": wz.set_base(b.get("path"))},
        "browse": lambda b: wz.browse(b.get("path"), bool(b.get("files"))),
        "presets": lambda b: wz.presets(),
        "library_look": lambda b: wz.library_look(b.get("path") or ""),
    }
    PROJECT = {
        "open": lambda st, b: None,
        "add_files": lambda st, b: wz.add_files(st, b.get("folder") or ""),
        "set_samples": lambda st, b: wz.set_samples(st, b.get("samples") or []) and None,
        "remove_sample": lambda st, b: wz.remove_sample(st, b.get("id")) and None,
        "samples_import": lambda st, b: wz.import_samples_csv(st, b.get("text") or ""),
        "relink": lambda st, b: wz.relink(st, b.get("folder") or ""),
        "library_add": lambda st, b: wz.library_add(st, b.get("path") or "", b.get("seq_col"), b.get("id_col"), b.get("library_id"), b.get("name")) and None,
        "library_remove": lambda st, b: wz.library_remove(st, b.get("library_id"), b.get("path")) and None,
        "library_detect": lambda st, b: wz.library_detect(st, b.get("library_id")),
        "set_library": lambda st, b: wz.set_library(st, b.get("library_id"), b.get("name"), b.get("adapters"), b.get("own")) and None,
        "settings": lambda st, b: wz.set_settings(st, b.get("adapters"), b.get("lib_adapters"), b.get("advanced"), b.get("account")) and None,
        "problems": lambda st, b: wz.problems(st, bool(b.get("for_check"))),
        "check_start": lambda st, b: wz.start_check(st),
        "check_status": lambda st, b: wz.check_status(st),
        "review": lambda st, b: wz.review(st),
        "scripts": lambda st, b: wz.scripts(st),
        "run_start": lambda st, b: wz.start_run(st),
        "run_status": lambda st, b: wz.run_status(st, b.get("run_dir")),
        "run_cancel": lambda st, b: wz.cancel_run(st, b.get("run_dir")),
        "run_resume": lambda st, b: wz.resume_run(st, b.get("run_dir"), b.get("more")),
        "results": lambda st, b: wz.results(st, b.get("run_dir")),
        "table": lambda st, b: wz.table(st, b.get("run_dir"), b.get("name"), b.get("q"), b.get("sort"), b.get("desc"), b.get("page"), b.get("size")),
        "rerun": lambda st, b: wz.rerun(st, b.get("run_dir")),
    }

    @app.post("/api/do/{action}")
    async def do(action: str, request: Request):
        from starlette.concurrency import run_in_threadpool
        try:
            body = await request.json()
        except Exception:
            body = {}

        def work():
            if action in GLOBAL:
                return {"ok": True, "result": GLOBAL[action](body)}
            if action in PROJECT:
                st = wz.load(body.get("dir") or "")
                result = PROJECT[action](st, body)
                return {"ok": True, "result": result, "project": wz.public(wz.load(st["dir"]))}
            raise wz.UserError("Unknown action.")
        try:
            return await run_in_threadpool(work)
        except wz.UserError as e:
            return JSONResponse({"ok": False, "error": str(e)}, status_code=400)
        except Exception as e:                       # never show a stack trace; keep the detail for support
            return JSONResponse({"ok": False, "error": "Something went wrong inside the tool. Please show this to whoever supports you.",
                                 "detail": "%s: %s" % (type(e).__name__, e)}, status_code=500)

    @app.get("/api/samples.csv")
    def samples_csv(dir: str):
        try:
            text = wz.samples_csv(wz.load(dir))
        except wz.UserError as e:
            return PlainTextResponse(str(e), status_code=400)
        return PlainTextResponse(text, media_type="text/csv", headers={"Content-Disposition": 'attachment; filename="samples.csv"'})

    @app.get("/api/report")
    def report(dir: str, run: str = ""):
        try:
            path = wz.report_path(wz.load(dir), run or None)
        except wz.UserError as e:
            return PlainTextResponse(str(e), status_code=404)
        return HTMLResponse(open(path).read())

    @app.get("/api/file")
    def file(dir: str, name: str, run: str = "", download: int = 0):
        """One file from a run's reports folder: a plot, a table, the run report, or run.json."""
        try:
            path = wz.report_file(wz.load(dir), run or None, name)
        except wz.UserError as e:
            return PlainTextResponse(str(e), status_code=404)
        kind = {"png": "image/png", "pdf": "application/pdf", "csv": "text/csv", "html": "text/html", "txt": "text/plain", "json": "application/json"}[name.rsplit(".", 1)[-1]]
        return FileResponse(path, media_type=kind, filename=name if download else None)

    app.mount("/static", StaticFiles(directory=os.path.join(HERE, "static")), name="static")
    return app


def main():
    guard.require_compute_node()
    import uvicorn
    ap = argparse.ArgumentParser()
    ap.add_argument("--session-file", required=True)
    a = ap.parse_args()
    token = secrets.token_urlsafe(32)
    sock = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    sock.bind(("0.0.0.0", 0))                                   # the system picks a free port
    port = sock.getsockname()[1]
    node = socket.gethostname().split(".")[0]
    path = os.path.expanduser(a.session_file)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)     # owner-only: it holds the token
    with os.fdopen(fd, "w") as fh:
        fh.write("%s %d %s\n" % (node, port, token))
    app = create_app(token, os.environ.get("SLURM_JOB_ID"), os.environ.get("SLURM_JOB_ACCOUNT"))
    print("cDNA Display Studio is running on %s (port chosen at random; token not shown)" % node, flush=True)
    config = uvicorn.Config(app, access_log=False, log_level="warning")  # no access log: URLs can carry the token
    try:
        uvicorn.Server(config).run(sockets=[sock])
    finally:
        try:
            os.remove(path)
        except OSError:
            pass


if __name__ == "__main__":
    main()
