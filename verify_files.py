"""Check the distributed files against the included SHA-256 manifest."""
from hashlib import sha256
from pathlib import Path

root = Path(__file__).resolve().parent
items = (root / "SHA256SUMS").read_text(encoding="ascii").splitlines()
if not items:
    raise ValueError("Empty manifest")
for line in items:
    digest, filename = line.split("  ", 1)
    path = (root / filename).resolve()
    if not path.is_relative_to(root) or sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Checksum mismatch in {filename}")
print(f"Verified {len(items)} files against SHA256SUMS.")
