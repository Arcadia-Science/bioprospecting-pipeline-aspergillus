"""Model inputs follow saved run configuration and reject ambiguous source bytes."""

from pathlib import Path

import pytest
from asp_core.inputs import full_model, model_uris


def test_saved_model_locations_and_ambiguity():
    class Store:
        different = False

        def files_by_stem(self, root, suffix):
            assert root == "s3://saved-bucket/saved/models" and suffix == ".pdb"
            return {"P1": ("species1/P1.pdb", "species2/P1.pdb")}

        def get(self, uri):
            return Path(uri.rsplit("/", 2)[-2]) / "P1.pdb", {
                "sha256": uri if self.different else "same bytes"
            }

    store = Store()
    config = {"afdb": {"bucket": "saved-bucket", "structures_prefix": "/saved/models/"}}
    assert len(model_uris(store, config, "P1")) == 2
    assert full_model(store, config, "P1") == Path("species1/P1.pdb")
    assert full_model(store, config, "missing") is None
    store.different = True
    with pytest.raises(ValueError, match="Multiple different"):
        full_model(store, config, "P1")
