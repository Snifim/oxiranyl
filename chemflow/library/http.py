"""Library-only loopback routes shared by the browser and desktop."""
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import base64
import json
import logging
import os
from pathlib import Path
import shutil
import subprocess
import sys
import threading
import time
from urllib.parse import quote, unquote, urlsplit

from . import sources
from .store import Library, view

WEB=Path(__file__).resolve().parents[1]/"web"
VENDOR=WEB.parents[1]/"build"/"library"/"package"/"build"/"3Dmol-min.js"
INIT=threading.Lock()


def catalog(server):
    with INIT:
        if not hasattr(server,"library"):
            home=Path.home()/(".local/share" if sys.platform!="darwin" else "Library/Application Support")
            server.library=Library(home/"Oxiranyl"/"Structure Library")
        return server.library


def reply(h,raw,fmt,status=200,**headers):
    h.send_response(status)
    for key,value in {"Content-Type":fmt,"Content-Length":str(len(raw)),"Cache-Control":"no-store",
            "Referrer-Policy":"no-referrer","X-Content-Type-Options":"nosniff",
            "Content-Security-Policy":"default-src 'self'; frame-ancestors 'none'; object-src 'none'; base-uri 'none'; img-src 'self' data: blob:; style-src 'self' 'unsafe-inline'; worker-src 'self' blob:",
            **headers}.items():
        h.send_header(key,str(value))
    h.end_headers()
    h.wfile.write(raw)


def serve(h):
    try:
        return route(h)
    except (BrokenPipeError,ConnectionResetError):
        pass
    except Exception as exc:
        logging.warning(json.dumps(dict(event="library_error",error=type(exc).__name__)))
        msg=str(exc) if isinstance(exc,(OSError,ValueError,EOFError)) else "Unable to read this response or library record."
        reply(h,msg[:260].encode(),"text/plain; charset=utf-8",400)


def route(h):
    if h.headers.get("Host")!=h.server.authority:
        return reply(h,b"Local requests only","text/plain",403)
    path=urlsplit(h.path).path.removeprefix("/library/")
    if h.command=="GET":
        if path in ("","library.js","library.css","3Dmol-min.js"):
            asset=WEB/(path or "library.html")
            if path=="3Dmol-min.js" and not asset.exists():
                asset=VENDOR
            fmt={".js":"text/javascript",".html":"text/html",".css":"text/css"}[asset.suffix]
            return reply(h,asset.read_bytes(),fmt+"; charset=utf-8")
        if path.startswith("export/"):
            _,uid,sha=path.split("/")
            p,name=catalog(h.server).original(uid,sha)
            with p.open("rb") as f:
                h.send_response(200)
                h.send_header("Content-Length",str(p.stat().st_size))
                h.send_header("Content-Type","application/octet-stream")
                h.send_header("Content-Disposition","attachment; filename*=UTF-8''"+quote(Path(name).name,safe=""))
                h.end_headers()
                shutil.copyfileobj(f,h.wfile,256*1024)
            return
        return reply(h,b"Unknown asset","text/plain",404)
    if (h.headers.get("Origin")!="http://"+h.server.authority or
            h.headers.get("X-Oxiranyl")!="library" or "Transfer-Encoding" in h.headers):
        return reply(h,b"Local requests only","text/plain",403)
    n=int(h.headers.get("Content-Length","-1"))
    lib=catalog(h.server)
    if path=="import":
        result=lib.import_file(h.rfile,unquote(h.headers["X-Name"]),n)
    else:
        if not 0<n<=64000:
            raise ValueError("Invalid request size.")
        a=json.loads(h.rfile.read(n))
        uid=a.get("id")
        if path=="list":
            result={"rows":lib.saved(),"prefs":lib.prefs()}
        elif path=="search":
            result=lib.discover(a["source"],a["q"],int(a["page"]),a.get("offline",False))
        elif path=="edit":
            result=lib.edit(uid,a)
        elif path=="prefs":
            result=lib.prefs(a)
        elif path=="transfer-mode":
            result=lib.set_offline(a["offline"])
        elif path=="queue":
            result=lib.enqueue(uid,int(a["index"]))
        elif path=="jobs":
            result=lib.jobs()
        elif path in ("retry","cancel"):
            lib.control(uid,path=="retry")
            result=True
        elif path=="thumbnail":
            if lib.offline:
                raise ValueError("Offline. Remote thumbnails paused.")
            with sources.connect(lib.details(uid)["thumbnail"]) as r:
                data=r.read(1024**2)
                mime=r.headers.get_content_type()
                if mime not in ("image/jpeg","image/png","image/webp"):
                    raise ValueError("Thumbnail unavailable.")
                return reply(h,data,mime)
        elif path=="reveal":
            p,_=lib.original(uid,a["sha"])
            if sys.platform=="darwin":
                subprocess.Popen(["/usr/bin/open","-R",str(p)])
            elif sys.platform=="win32":
                os.startfile(p.parent)
            else:
                subprocess.Popen(["xdg-open",str(p.parent)])
            result=True
        elif path=="preview":
            if a.get("sha"):
                p,name=lib.original(uid,a["sha"])
                with p.open("rb") as stream:
                    data,stride=view(stream,name)
            else:
                spec=lib.details(uid)["files"][a["index"]]
                name=spec["name"]
                for attempt in range(3):
                    if lib.offline:
                        raise ValueError("Offline. Choose a local preview.")
                    try:
                        with sources.connect(spec["url"]) as stream:
                            data,stride=view(stream,name)
                        break
                    except (EOFError, ConnectionError, TimeoutError):
                        if attempt==2:
                            raise ValueError("Transfer interrupted. Download the file to retry with resume support.")
                        time.sleep(2**attempt)
            suffix = Path(name.lower().removesuffix(".gz")).suffix.lower()
            if suffix in (".mol", ".sdf", ".cdxml") and sys.flags.isolated:
                worker = WEB.parents[2]/"properties/worker.py"
                if not worker.is_file() or len(data) > 8*1024*1024:
                    raise ValueError("Use the Mac app and a structure up to 8 MiB.")
                payload = dict(action="preview", name="preview"+suffix,
                               bytes=base64.b64encode(data).decode("ascii"))
                try:
                    proc = subprocess.run([sys.executable, "-I", "-B", str(worker)],
                                          input=json.dumps(payload).encode(), capture_output=True,
                                          check=True, timeout=45)
                    result = json.loads(proc.stdout)
                except subprocess.SubprocessError as exc:
                    raise ValueError("Local structure preview failed.") from exc
                if "error" in result:
                    raise ValueError(result["error"])
                return reply(h, proc.stdout, "application/json", **{"X-Structure": "records"})
            return reply(h,data,"application/octet-stream",**{"X-Stride":stride})
        else:
            raise ValueError("Unknown operation.")
    reply(h,json.dumps(result,allow_nan=False).encode(),"application/json")


class Handler(BaseHTTPRequestHandler):
    def log_message(self,*args):
        pass
    do_GET=serve
    do_POST=serve


def desktop(helper):
    logging.basicConfig(level=logging.INFO,format="%(message)s")
    with ThreadingHTTPServer(("127.0.0.1",0),Handler) as server:
        server.authority="127.0.0.1:"+str(server.server_port)
        threading.Thread(target=server.serve_forever,daemon=True).start()
        try:
            subprocess.run([helper,"http://"+server.authority+"/library/"],check=True)
        finally:
            server.shutdown()
