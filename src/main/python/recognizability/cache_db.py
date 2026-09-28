from pathlib import Path
import sqlite3
import pickle
import zlib

# ======================
# Paths
# ======================
BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / "cache"
BLOB_DIR = CACHE_DIR / "blobs"
DB = CACHE_DIR / "dotbDB.sqlite"

CACHE_DIR.mkdir(parents=True, exist_ok=True)
BLOB_DIR.mkdir(parents=True, exist_ok=True)


# ======================
# SQLite init (index only)
# ======================
def _init_db():
    conn = sqlite3.connect(DB)
    cur = conn.cursor()
    cur.execute("""
        CREATE TABLE IF NOT EXISTS cache (
            key TEXT PRIMARY KEY,
            path TEXT
        )
    """)
    conn.commit()
    conn.close()

_init_db()


# ======================
# Helpers
# ======================
def _key_to_path(key: str) -> Path:
    return BLOB_DIR / f"{key}.bin"


def _pack(value):
    """pickle -> zlib compress"""
    return zlib.compress(
        pickle.dumps(value, protocol=pickle.HIGHEST_PROTOCOL),
        level=6
    )


def _unpack(blob):
    """zlib decompress -> pickle"""
    return pickle.loads(zlib.decompress(blob))


# ======================
# GET
# ======================
def get(key):
    conn = sqlite3.connect(DB)
    cur = conn.cursor()

    cur.execute("SELECT path FROM cache WHERE key=?", (key,))
    row = cur.fetchone()
    conn.close()

    if row is None:
        return None

    path = Path(row[0])
    if not path.exists():
        return None

    with open(path, "rb") as f:
        return _unpack(f.read())


# ======================
# SET
# ======================
def set_value(key, value):
    path = _key_to_path(key)

    with open(path, "wb") as f:
        f.write(_pack(value))

    conn = sqlite3.connect(DB)
    cur = conn.cursor()

    cur.execute(
        "INSERT OR REPLACE INTO cache(key, path) VALUES (?, ?)",
        (key, str(path))
    )

    conn.commit()
    conn.close()