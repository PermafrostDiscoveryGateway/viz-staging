"""Tiles must hold plain Python ints, so that writing them as strings gives
'Tile(x=5, y=3, z=4)' under numpy 2 rather than
'Tile(x=np.int64(5), y=np.int64(3), z=4)'."""

import re

import geopandas as gpd
import morecantile
import numpy as np
import pytest
from shapely.geometry import box

from pdgstaging.Grid import TMSGrid
from pdgstaging.operations import stage_source
from pdgstaging.TilePathManager import TilePathManager

CLEAN = re.compile(r"^Tile\(x=\d+, y=\d+, z=\d+\)$")
PROPERTIES = {
    "area": "area", "centroid_x": "centroid_x", "centroid_y": "centroid_y",
    "filename": "filename", "identifier": "identifier", "tile": "tile",
    "centroid_tile": "centroid_tile", "centroid_within_tile": "centroid_within_tile",
}


def assert_plain_ints(tile):
    assert all(type(v) is int for v in (tile.x, tile.y, tile.z)), repr(tile)
    assert CLEAN.match(str(tile)), str(tile)


def test_staged_tile_attributes_have_no_numpy_wrappers(tmp_path):
    source = tmp_path / "source.gpkg"
    gpd.GeoDataFrame(
        geometry=[box(10, 10, 30, 30), box(-60, -40, -50, -30)], crs="EPSG:4326"
    ).to_file(source)

    paths = stage_source(
        source,
        tmp_path / "shards",
        "one",
        tms_id="WGS1984Quad",
        z=3,
        path_structure=("tms", "z", "x", "y"),
        properties=PROPERTIES,
    )

    assert paths
    for path in paths:
        gdf = gpd.read_file(path)
        for column in ("tile", "centroid_tile"):
            bad = [v for v in gdf[column] if not CLEAN.match(v)]
            assert not bad, f"{path.name} {column}: {bad[:3]}"


def test_grid_tiles_hold_python_ints():
    grid = TMSGrid(tms_id="WGS1984Quad", z=3, bounds=[-180, -90, 180, 90])

    assert_plain_ints(grid.tile_from_rc(np.int64(2), np.int64(5)))
    for tile in grid.tiles_from_xy([20.0, -55.0], [20.0, -35.0]):
        assert_plain_ints(tile)


def test_tile_path_manager_tiles_hold_python_ints():
    tiles = TilePathManager(tms_id="WGS1984Quad", path_structure=["tms", "z", "x", "y"])
    tile = morecantile.Tile(np.int64(5), np.int64(3), np.int64(4))

    assert_plain_ints(tiles.tile(np.int64(5), np.int64(3), np.int64(4)))
    assert_plain_ints(tiles.get_parent_tile(tile))
    for child in tiles.get_child_tiles(tile):
        assert_plain_ints(child)


def test_tile_from_str_parses_tile_strings():
    tile = TilePathManager.tile_from_str("Tile(x=5, y=3, z=4)")
    assert tile == morecantile.Tile(5, 3, 4)
    assert_plain_ints(tile)
    with pytest.raises(ValueError, match="Expected 3 numbers"):
        TilePathManager.tile_from_str("Tile(x=5, y=3)")
