#!/usr/bin/env python3

"""Convert QUDA-LapH's per-level HDF5 output to SymCorr's mode-axis layout."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import h5py
import numpy as np


def _decode_complex(dataset: h5py.Dataset) -> np.ndarray:
    array = np.asarray(dataset)
    if np.issubdtype(array.dtype, np.complexfloating):
        return np.asarray(array, dtype=np.complex128)
    if array.dtype.fields and {"r", "i"}.issubset(array.dtype.fields):
        return np.asarray(array["r"], dtype=np.float64) + 1j * np.asarray(
            array["i"], dtype=np.float64
        )
    raise TypeError(
        f"unsupported eigenvector dtype {array.dtype}; expected complex or compound r/i"
    )


def copy_eigenvalues(
    source: h5py.File, target: h5py.File, number_times: int, number_modes: int
) -> None:
    """Copy /eigenvalues (time, mode) if the file has it; files written before 2026-12-23 do not."""
    values = source.get("/eigenvalues")
    if values is None:
        print("no /eigenvalues in the input: only the eigenvectors are converted")
        return
    if values.ndim != 2 or values.shape[0] != number_times or values.shape[1] < number_modes:
        raise ValueError(
            f"/eigenvalues has shape {values.shape}; expected ({number_times}, >={number_modes})"
        )
    copied = target.create_dataset("eigenvalues", data=values[:, :number_modes])
    for name, value in values.attrs.items():
        copied.attrs[name] = value


def convert(input_path: Path, output_path: Path, number_modes: int) -> None:
    with h5py.File(input_path, "r") as source:
        group = source.get("/eigenvectors")
        if not isinstance(group, h5py.Group):
            raise ValueError(f"missing /eigenvectors group in {input_path}")
        first_name = "level_0"
        if first_name not in group:
            raise ValueError(f"missing /eigenvectors/{first_name} in {input_path}")
        first_level = _decode_complex(group[first_name])
        if first_level.ndim != 5:
            raise ValueError(
                f"{first_name} has rank {first_level.ndim}; expected (time,z,y,x,color)"
            )

        output_shape = first_level.shape + (number_modes,)
        output_chunks = (1,) + first_level.shape[1:] + (1,)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        with h5py.File(output_path, "w") as target:
            dataset = target.create_dataset(
                "eigenvectors",
                shape=output_shape,
                dtype=np.complex128,
                chunks=output_chunks,
            )
            dataset.attrs["axes"] = json.dumps(
                ["time", "z", "y", "x", "color", "mode"]
            )
            target.attrs["source_file"] = str(input_path)
            target.attrs["number_modes"] = number_modes

            for mode in range(number_modes):
                dataset_name = f"level_{mode}"
                if dataset_name not in group:
                    raise ValueError(
                        f"missing /eigenvectors/{dataset_name} in {input_path}"
                    )
                level = first_level if mode == 0 else _decode_complex(group[dataset_name])
                if level.shape != first_level.shape:
                    raise ValueError(
                        f"{dataset_name} shape {level.shape} differs from level_0 "
                        f"shape {first_level.shape}"
                    )
                dataset[..., mode] = level
            copy_eigenvalues(source, target, first_level.shape[0], number_modes)
            target.flush()


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Normalize QUDA-LapH eigenvectors for the SymCorr HDF5 provider."
    )
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--number-modes", type=int, default=64)
    args = parser.parse_args()
    convert(args.input, args.output, args.number_modes)
    print(args.output)


if __name__ == "__main__":
    main()
