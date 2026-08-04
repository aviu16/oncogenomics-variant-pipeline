import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from oncogenomics.client import CBioPortalClient


class _Response:
    def __init__(self, payload):
        self.payload = payload

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False

    def read(self):
        return json.dumps(self.payload).encode("utf-8")


class ClientTests(unittest.TestCase):
    def test_get_json_caches_successful_response(self):
        with tempfile.TemporaryDirectory() as directory:
            client = CBioPortalClient(cache_dir=Path(directory))
            with patch("oncogenomics.client.urlopen", return_value=_Response([{"id": 1}])) as mocked:
                first = client.get_json("studies")
                second = client.get_json("studies")
            self.assertEqual(first, second)
            self.assertEqual(mocked.call_count, 1)


if __name__ == "__main__":
    unittest.main()

