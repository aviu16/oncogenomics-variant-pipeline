"""Small cBioPortal API client with deterministic filesystem caching."""

from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen


class CBioPortalError(RuntimeError):
    """Raised when cBioPortal cannot satisfy a request after retries."""


class CBioPortalClient:
    def __init__(
        self,
        base_url: str = "https://www.cbioportal.org/api",
        cache_dir: str | Path = ".cache/cbioportal",
        timeout: float = 30.0,
        retries: int = 3,
    ) -> None:
        self.base_url = base_url.rstrip("/")
        self.cache_dir = Path(cache_dir)
        self.timeout = timeout
        self.retries = retries

    def _cache_path(self, url: str) -> Path:
        digest = hashlib.sha256(url.encode("utf-8")).hexdigest()[:20]
        return self.cache_dir / f"{digest}.json"

    def get_json(
        self,
        path: str,
        params: dict[str, Any] | None = None,
        refresh: bool = False,
    ) -> Any:
        query = urlencode(params or {}, doseq=True)
        url = f"{self.base_url}/{path.lstrip('/')}"
        if query:
            url = f"{url}?{query}"
        cache_path = self._cache_path(url)
        if cache_path.exists() and not refresh:
            return json.loads(cache_path.read_text(encoding="utf-8"))["response"]

        request = Request(
            url,
            headers={
                "Accept": "application/json",
                "User-Agent": "OncoVariantPipeline/0.1 (research portfolio)",
            },
        )
        last_error: Exception | None = None
        for attempt in range(self.retries):
            try:
                with urlopen(request, timeout=self.timeout) as response:
                    payload = json.loads(response.read().decode("utf-8"))
                cache_path.parent.mkdir(parents=True, exist_ok=True)
                cache_path.write_text(
                    json.dumps(
                        {"url": url, "retrieved_at_epoch": time.time(), "response": payload},
                        indent=2,
                    ),
                    encoding="utf-8",
                )
                return payload
            except (HTTPError, URLError, TimeoutError, json.JSONDecodeError) as exc:
                last_error = exc
                if attempt + 1 < self.retries:
                    time.sleep(2**attempt)
        raise CBioPortalError(f"Request failed after {self.retries} attempts: {url}") from last_error

    def sample_ids(self, study_id: str, refresh: bool = False) -> list[str]:
        return self.get_json(
            f"sample-lists/{study_id}_all/sample-ids",
            refresh=refresh,
        )

    def mutations_for_gene(
        self,
        study_id: str,
        entrez_gene_id: int,
        refresh: bool = False,
    ) -> list[dict[str, Any]]:
        return self.get_json(
            f"molecular-profiles/{study_id}_mutations/mutations",
            params={
                "sampleListId": f"{study_id}_all",
                "entrezGeneId": entrez_gene_id,
                "projection": "DETAILED",
                "pageSize": 100000,
            },
            refresh=refresh,
        )

    def panel_mutations(
        self,
        study_id: str,
        genes: dict[str, int],
        refresh: bool = False,
    ) -> list[dict[str, Any]]:
        records: list[dict[str, Any]] = []
        for symbol, entrez_id in genes.items():
            rows = self.mutations_for_gene(study_id, entrez_id, refresh=refresh)
            for row in rows:
                row.setdefault("gene", {"hugoGeneSymbol": symbol, "entrezGeneId": entrez_id})
            records.extend(rows)
        return records

