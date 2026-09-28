import sqlite3
import os

os.makedirs("cache/blobs", exist_ok=True)

conn = sqlite3.connect("cache/dotbDB.sqlite")
cur = conn.cursor()

cur.execute("""
CREATE TABLE IF NOT EXISTS cache (
    key TEXT PRIMARY KEY,
    path TEXT
)
""")

conn.commit()
conn.close()

print("cache initialized")