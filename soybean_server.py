#!/usr/bin/env python3
"""
Soybean Atlas unified server — port 3000
Routes:
  /                 → static frontend files
  /gwas_runs/       → GWAS result files
  /run-r            → GWAS backend :8765
  /health           → GWAS backend :8765
  /editor-code      → GWAS backend :8765
  /result/          → GWAS backend :8765
  /api/gbs/         → GBS backend  :8788
  /api/mutation/    → Mutation API  :8790
"""
import http.server, os, urllib.request, urllib.error
from pathlib import Path

FRONTEND   = Path("/mnt/g/soybean_atlas/WEBSITE/Soybean-Genomics-Atlas")
GWAS_RUNS  = FRONTEND / "gwas_runs"
GWAS       = "http://127.0.0.1:8765"
GBS        = "http://127.0.0.1:8788"
MUTATION   = "http://127.0.0.1:8790"
POSTGWAS   = "http://127.0.0.1:8791"
LD_ANALYSIS = "http://127.0.0.1:8792"
CLUMPING   = "http://127.0.0.1:8793"
NETWORK    = "http://127.0.0.1:8794"
TF_ANALYSIS= "http://127.0.0.1:8795"

GWAS_PATHS    = ("/run-r", "/health", "/editor-code", "/result/")
GBS_PREFIX    = "/api/gbs/"
MUTATION_PREFIX = "/api/mutation/"

class AtlasHandler(http.server.SimpleHTTPRequestHandler):

    def do_OPTIONS(self):
        self.send_response(204)
        self._cors()
        self.end_headers()

    def do_GET(self):
        p = self.path.split("?")[0]
        if any(p == x or p.startswith(x) for x in GWAS_PATHS):
            self._proxy(GWAS, self.path)
        elif p.startswith("/api/postgwas/"):
            self._proxy(POSTGWAS, "/" + p[len("/api/postgwas/"):])
        elif p.startswith("/api/tf/"):
            self._proxy(TF_ANALYSIS, "/" + p[len("/api/tf/"):])
        elif p.startswith("/api/network/"):
            self._proxy(NETWORK, "/" + p[len("/api/network/"):])
        elif p.startswith("/api/clump/"):
            self._proxy(CLUMPING, "/" + p[len("/api/clump/"):])
        elif p.startswith("/api/tf/"):
            self._proxy(TF_ANALYSIS, "/" + p[len("/api/tf/"):])
        elif p.startswith("/api/network/"):
            self._proxy(NETWORK, "/" + p[len("/api/network/"):])
        elif p.startswith("/api/clump/"):
            self._proxy(CLUMPING, "/" + p[len("/api/clump/"):])
        elif p.startswith("/api/ld/"):
            self._proxy(LD_ANALYSIS, "/" + p[len("/api/ld/"):])
        elif p.startswith("/files/"):
            self._proxy(LD_ANALYSIS, p)
        elif p.startswith(GBS_PREFIX):
            fwd = "/" + p[len(GBS_PREFIX):]
            self._proxy(GBS, fwd + (self.path[len(p):] if "?" in self.path else ""))
        elif p.startswith(MUTATION_PREFIX):
            fwd = "/" + p[len(MUTATION_PREFIX):]
            self._proxy(MUTATION, fwd)
        elif p.startswith("/gwas_runs/"):
            self._serve_run_file(p)
        else:
            self.directory = str(FRONTEND)
            super().do_GET()

    def do_POST(self):
        p = self.path.split("?")[0]
        if any(p == x or p.startswith(x) for x in GWAS_PATHS):
            self._proxy(GWAS, self.path)
        elif p.startswith("/api/postgwas/"):
            self._proxy(POSTGWAS, "/" + p[len("/api/postgwas/"):])
        elif p.startswith("/api/tf/"):
            self._proxy(TF_ANALYSIS, "/" + p[len("/api/tf/"):])
        elif p.startswith("/api/network/"):
            self._proxy(NETWORK, "/" + p[len("/api/network/"):])
        elif p.startswith("/api/clump/"):
            self._proxy(CLUMPING, "/" + p[len("/api/clump/"):])
        elif p.startswith("/api/tf/"):
            self._proxy(TF_ANALYSIS, "/" + p[len("/api/tf/"):])
        elif p.startswith("/api/network/"):
            self._proxy(NETWORK, "/" + p[len("/api/network/"):])
        elif p.startswith("/api/clump/"):
            self._proxy(CLUMPING, "/" + p[len("/api/clump/"):])
        elif p.startswith("/api/ld/"):
            self._proxy(LD_ANALYSIS, "/" + p[len("/api/ld/"):])
        elif p.startswith("/files/"):
            self._proxy(LD_ANALYSIS, p)
        elif p.startswith(GBS_PREFIX):
            fwd = "/" + p[len(GBS_PREFIX):]
            self._proxy(GBS, fwd)
        elif p.startswith(MUTATION_PREFIX):
            fwd = "/" + p[len(MUTATION_PREFIX):]
            self._proxy(MUTATION, fwd)
        else:
            self.send_error(404)

    def _proxy(self, backend, path):
        url = backend + path
        length = int(self.headers.get("Content-Length", 0))
        body = self.rfile.read(length) if length else None
        headers = {k: v for k, v in self.headers.items()
                   if k.lower() not in ("host", "content-length")}
        try:
            req = urllib.request.Request(
                url, data=body, headers=headers, method=self.command)
            with urllib.request.urlopen(req, timeout=7300) as resp:
                data = resp.read()
                self.send_response(resp.status)
                for k, v in resp.headers.items():
                    if k.lower() in ("content-type", "content-length"):
                        self.send_header(k, v)
                self._cors()
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)
        except urllib.error.HTTPError as e:
            data = e.read()
            self.send_response(e.code)
            self._cors()
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)
        except Exception as e:
            self.send_error(502, str(e))

    def _serve_run_file(self, path):
        rel = path[len("/gwas_runs/"):]
        file_path = (GWAS_RUNS / rel).resolve()
        try:
            file_path.relative_to(GWAS_RUNS.resolve())
        except ValueError:
            self.send_error(403); return
        if not file_path.is_file():
            self.send_error(404); return
        import mimetypes
        mime, _ = mimetypes.guess_type(str(file_path))
        data = file_path.read_bytes()
        self.send_response(200)
        self.send_header("Content-Type", mime or "application/octet-stream")
        self.send_header("Content-Length", str(len(data)))
        self._cors()
        self.end_headers()
        self.wfile.write(data)

    def _cors(self):
        self.send_header("Access-Control-Allow-Origin", "*")
        self.send_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
        self.send_header("Access-Control-Allow-Headers", "*")
        self.send_header("Cross-Origin-Resource-Policy", "cross-origin")

    def log_message(self, fmt, *args):
        print(f"[Atlas] {fmt % args}")

os.chdir(str(FRONTEND))
print("Soybean Atlas server: http://localhost:3000")
http.server.ThreadingHTTPServer(("", 3000), AtlasHandler).serve_forever()
