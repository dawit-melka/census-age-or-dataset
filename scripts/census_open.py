"""Open the CELLxGENE Census directly from its public S3 bucket (release directory host is blocked here)."""
import os, urllib.parse, cellxgene_census
_px = urllib.parse.urlparse(os.environ.get("HTTPS_PROXY") or os.environ.get("https_proxy"))
CENSUS_VERSION = "2025-11-08"
URI = f"s3://cellxgene-census-public-us-west-2/cell-census/{CENSUS_VERSION}/soma/"
TILEDB_CFG = {
    "vfs.s3.region": "us-west-2",
    "vfs.s3.no_sign_request": "true",
    "vfs.s3.proxy_scheme": "http",
    "vfs.s3.proxy_host": _px.hostname,
    "vfs.s3.proxy_port": str(_px.port),
    "vfs.s3.ca_file": "/root/.ccr/ca-bundle.crt",
    "soma.init_buffer_bytes": str(256 * 1024**2),
    "sm.mem.total_budget": str(6 * 1024**3),
}
def open_census():
    return cellxgene_census.open_soma(uri=URI, tiledb_config=TILEDB_CFG)
