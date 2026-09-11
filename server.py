"""
HeartOmicsAtlas FastAPI Server

Serves the React frontend and handles AI chat requests.
"""

from fastapi import FastAPI, Request, HTTPException
from fastapi.staticfiles import StaticFiles
from fastapi.responses import FileResponse, JSONResponse, PlainTextResponse, Response
from fastapi.middleware.cors import CORSMiddleware
from pathlib import Path
from typing import List, Dict, Any
import os

from ai import process_chat

app = FastAPI(title="HeartOmicsAtlas", docs_url=None, redoc_url=None)

# CORS middleware
app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

# Paths
BASE_DIR = Path(__file__).parent
FRONTEND_DIST = BASE_DIR / "frontend" / "dist"
DATA_DIR = BASE_DIR.parent / "data"  # ../data relative to HeartOmics


# ---------------------------------------------------------------------------
# AI Chat endpoint
# ---------------------------------------------------------------------------

@app.post("/chat")
async def chat(request: Request):
    """Handle AI chat requests."""
    # Size limit
    content_length = request.headers.get("content-length")
    if content_length and int(content_length) > 256_000:
        raise HTTPException(status_code=413, detail="Request too large")
    
    try:
        history: List[Dict[str, Any]] = await request.json()
    except Exception:
        raise HTTPException(status_code=400, detail="Invalid JSON")
    
    status_code, response_data = process_chat(history)
    
    return JSONResponse(content=response_data, status_code=status_code)


# ---------------------------------------------------------------------------
# Data endpoints (external image files)
# ---------------------------------------------------------------------------

@app.get("/data/st/{path:path}")
async def data_st(path: str):
    """Serve spatial transcriptomics images."""
    if ".." in path:
        raise HTTPException(status_code=400, detail="Invalid path")
    file_path = DATA_DIR / "Xenium" / "Xenium figures" / path
    if not file_path.is_file():
        raise HTTPException(status_code=404, detail="File not found")
    return FileResponse(file_path, media_type="image/png")


@app.get("/data/sm/{path:path}")
async def data_sm(path: str):
    """Serve spatial metabolomics images."""
    if ".." in path:
        raise HTTPException(status_code=400, detail="Invalid path")
    file_path = DATA_DIR / "Spatial Metabolomics" / "Metaboliteimages" / path
    if not file_path.is_file():
        raise HTTPException(status_code=404, detail="File not found")
    return FileResponse(file_path, media_type="image/png")


# ---------------------------------------------------------------------------
# SEO
# ---------------------------------------------------------------------------

@app.get("/robots.txt")
async def robots():
    return PlainTextResponse("User-agent: *\nDisallow:\n")


@app.get("/sitemap.xml")
async def sitemap():
    return Response(
        content='<?xml version="1.0" encoding="UTF-8"?><urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9"></urlset>',
        media_type="application/xml"
    )


# ---------------------------------------------------------------------------
# Static files (React build)
# ---------------------------------------------------------------------------

# Mount assets directory if it exists
if (FRONTEND_DIST / "assets").is_dir():
    app.mount("/assets", StaticFiles(directory=FRONTEND_DIST / "assets"), name="assets")


@app.get("/vite.svg")
@app.get("/favicon.ico")
@app.get("/heart_logo_1.svg")
@app.get("/heart_logo_1.png")
async def static_root_files(request: Request):
    """Serve root-level static files."""
    filename = request.url.path.lstrip("/")
    file_path = FRONTEND_DIST / filename
    if file_path.is_file():
        return FileResponse(file_path)
    raise HTTPException(status_code=404, detail="File not found")


# ---------------------------------------------------------------------------
# SPA fallback - must be last
# ---------------------------------------------------------------------------

@app.get("/{path:path}")
async def spa_fallback(path: str):
    """
    Serve React SPA. 
    - If path matches a file in frontend/dist, serve it
    - Otherwise serve index.html for client-side routing
    """
    # Try to serve the exact file first
    if path:
        file_path = FRONTEND_DIST / path
        if file_path.is_file() and ".." not in path:
            return FileResponse(file_path)
    
    # SPA fallback: serve index.html
    index_path = FRONTEND_DIST / "index.html"
    if index_path.is_file():
        return FileResponse(index_path)
    
    raise HTTPException(status_code=404, detail="Frontend not built. Run: cd frontend && npm run build")


# ---------------------------------------------------------------------------
# Development runner
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    import uvicorn
    port = int(os.environ.get("PORT", 8000))
    uvicorn.run(app, host="0.0.0.0", port=port)
