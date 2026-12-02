r"""
ProtInsight web server (FastAPI).

Run it from the PROJECT ROOT (the folder that contains .venv, src and web):

    .venv\Scripts\python.exe -m uvicorn main:app --reload --app-dir web

Then open http://127.0.0.1:8000 in your browser.
(Bonus: http://127.0.0.1:8000/docs is an automatic test page for every endpoint below.)

This file only decides WHICH URL does WHAT. The actual science lives in pipeline.py.
"""

import mimetypes
from pathlib import Path

from fastapi import FastAPI, HTTPException
from fastapi.responses import FileResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel

import pipeline

# Windows reads file types from the registry, and some PCs have .js wrongly set to text/plain.
# Browsers refuse to run <script type="module"> files that arrive with the wrong type, so we
# state the correct type ourselves. (Symptom if this ever fails: a blank page and a console
# error saying "Expected a JavaScript module script ... MIME type".)
mimetypes.add_type("text/javascript", ".js")

# Build paths from this file's own location, so the server works no matter which
# folder you started it from.
BASE_DIR = Path(__file__).parent      # the web/ folder
STATIC_DIR = BASE_DIR / "static"      # web/static/ holds the HTML, CSS and JavaScript

app = FastAPI(title="ProtInsight")


class AnalyzeRequest(BaseModel):
    """The JSON the browser must send us. Anything else is rejected automatically (HTTP 422)."""
    sequence: str
    name: str = "Untitled"


@app.post("/api/analyze")
def analyze(request: AnalyzeRequest):
    # Plain `def`, not `async def`: the real pipeline is heavy CPU work, and FastAPI runs
    # plain functions in a worker thread so one slow request cannot freeze the whole server.
    try:
        return pipeline.run_analysis(request.sequence, request.name)
    except ValueError as error:
        # We raise ValueError for "the user's input is bad". Turn it into an
        # HTTP 400 response whose `detail` is a message the page can show.
        raise HTTPException(status_code=400, detail=str(error))


@app.get("/")
def home():
    # Visiting the bare address returns the home page.
    return FileResponse(STATIC_DIR / "index.html")


# Everything inside web/static/ is served under /static/...
# e.g. web/static/style.css  ->  http://127.0.0.1:8000/static/style.css
app.mount("/static", StaticFiles(directory=STATIC_DIR), name="static")
