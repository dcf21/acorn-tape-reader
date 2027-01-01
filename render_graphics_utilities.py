# -*- coding: utf-8 -*-
# render_graphics_utilities.py
#
# Utilities for drawing graphics stored in the formats of 8-bit computers.
#
# Copyright (C) 2026-2027 Dominic Ford <https://dcford.org.uk/>
#
# This code is free software; you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free Software
# Foundation; either version 3 of the License, or (at your option) any later
# version.
#
# You should have received a copy of the GNU General Public License along with
# this file; if not, write to the Free Software Foundation, Inc., 51 Franklin
# Street, Fifth Floor, Boston, MA  02110-1301, USA

# ----------------------------------------------------------------------------

"""
Utilities for drawing graphics which are stored in the native formats of 8-bit computers.
"""

import numpy as np

from math import ceil
from PIL import Image
from typing import Final, List, Optional, Tuple, Union

# Colours to use for graphics with one bit per pixel
palette_monochrome: Final[List[Tuple[int, int, int]]] = [(0, 0, 0), (255, 255, 255)]

# Factor by which to enlarge images
scaling: Final[int] = 2


def create_cell_image(byte_list: Union[bytes, bytearray], output: str, cell_width: int, cell_height: int,
                      cells_per_row: int, cell_size: Optional[int] = None,
                      palette: Optional[List[Tuple[int, int, int]]] = None) -> None:
    """
    Render a file as a sequence of rectangular cells, such as characters or sprites. The cells are laid out from left to
    right in rows. Within each cell, the bytes are arranged from left to right, and then from top to bottom.

    :param byte_list:
        The bytes to render
    :param output:
        The filename of the graphical output
    :param cell_width:
        The width of each cell / bytes
    :param cell_height:
        The height of each cell / lines
    :param cells_per_row:
        The number of cells to place in each row
    :param cell_size:
        The number of bytes used to store each cell. This may be larger than <cell_width * cell_height>, in which case
        the extra bytes at the end of each cell are not used.
    :param palette:
        The colours to use. This should have 2 entries for graphics with one bit per pixel, or 4 entries for graphics
        with two bits per pixel, which are drawn with each pixel twice as wide. Default black and white.
    :return:
        None
    """
    if cell_size is None:
        cell_size = cell_width * cell_height
    if palette is None:
        palette = palette_monochrome

    # Pad the file so that it fills a whole number of rows
    row_count: int = ceil(len(byte_list) / (cell_size * cells_per_row))
    padded: bytes = bytes(byte_list).ljust(row_count * cell_size * cells_per_row, b'\0')
    cells: np.ndarray = np.frombuffer(padded, dtype=np.uint8).reshape((row_count, cells_per_row, cell_size))
    cells = cells[:, :, :cell_width * cell_height].reshape((row_count, cells_per_row, cell_height, cell_width))

    # Reorder the bytes into lines which span the whole width of the image, and turn them into pixels
    lines: np.ndarray = cells.transpose((0, 2, 1, 3)).reshape((row_count * cell_height, -1))
    pixels: np.ndarray = np.unpackbits(lines, axis=1)
    if len(palette) == 4:
        pixels = (2 * pixels[:, ::2] + pixels[:, 1::2]).repeat(2, axis=1)
    save_image(image=np.asarray(palette)[pixels], output=output)


def save_image(image: np.ndarray, output: str) -> None:
    """
    Enlarge an image and save it as a PNG file.

    :param image:
        Array of pixels, with dimensions (height, width, RGB)
    :param output:
        The filename of the graphical output
    :return:
        None
    """
    save_compact_png(image=image.repeat(scaling, axis=0).repeat(scaling, axis=1), output=output)


def save_compact_png(image: np.ndarray, output: str) -> None:
    """
    Save an image as a PNG file. Images from 8-bit computers use very few colours, and so we store them with a colour
    palette, using as few bits per pixel as possible. This typically halves the size of the files.

    :param image:
        Array of pixels, with dimensions (height, width, RGB)
    :param output:
        The filename of the graphical output
    :return:
        None
    """
    image = image.astype(np.uint8)

    # Make a list of the distinct colours in the image, and the index within that list of the colour of each pixel
    colours: np.ndarray
    indices: np.ndarray
    colours, indices = np.unique(image.astype(np.uint32) @ np.array([0x10000, 0x100, 1], dtype=np.uint32),
                                 return_inverse=True)

    # PNG palettes can only contain up to 256 colours
    if len(colours) > 256:
        Image.fromarray(image).save(output, "PNG")
        return

    # Work out how many bits we need to store the colour of each pixel
    bit_depth: int = next(bits for bits in (1, 2, 4, 8) if len(colours) <= 2 ** bits)

    image_with_palette: Image.Image = Image.fromarray(indices.reshape(image.shape[:2]).astype(np.uint8)).convert('P')
    image_with_palette.putpalette([component for colour in colours.tolist()
                                   for component in (colour >> 16, (colour >> 8) & 0xFF, colour & 0xFF)])
    image_with_palette.save(output, "PNG", bits=bit_depth)
