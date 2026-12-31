# -*- coding: utf-8 -*-
# tape_parse_utilities.py
#
# The Python script in this file provides functions which are shared between
# the parsers for the tape formats used by different 8-bit computers.
#
# Copyright (C) 2022-2027 Dominic Ford <https://dcford.org.uk/>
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
Functions which are shared between the parsers for the tape formats used by different 8-bit computers.
"""

from operator import itemgetter
from typing import Callable, Dict, List, Optional, Tuple


def merge_recovered_items(items_by_config: Dict[int, List[dict]], qc_key: str, timing_margin: float,
                          end_time: Callable[[dict], float] = itemgetter('end_time'),
                          name_key: Optional[str] = None) -> Tuple[List[dict], int]:
    """
    We search each tape for files several times over, using a range of configurations (e.g. using the left/right audio
    channels, or measuring wave cycles from different phase positions). This function merges the lists of items (either
    files, or blocks of data) that were recovered with each configuration, keeping the best version of each item.

    :param items_by_config:
        Dictionary of the list of items recovered with each configuration. Each item is described by a dictionary.
    :param qc_key:
        The name of the dictionary field which indicates whether each item was successfully loaded.
    :param timing_margin:
        The maximum allowed mismatch between the time positions of an item seen with different configurations (sec).
    :param end_time:
        Function which returns the end time of an item.
    :param name_key:
        Optionally, the name of a dictionary field which must match for two items to be the same. Items where this
        field is None are rejected.
    :return:
        Tuple of [merged list of items in chronological order, ID of the configuration which recovered most bytes]
    """

    # Add up the total number of bytes recovered with each configuration
    bytes_by_config: Dict[int, int] = {config_id: sum([item['byte_count_without_error'] for item in items])
                                       for config_id, items in items_by_config.items()}

    # Sort configurations, with the one that recovered the most bytes first
    sorted_config_ids: List[int] = [item[0] for item in
                                    sorted(bytes_by_config.items(), key=itemgetter(1), reverse=True)]

    # Build a merged list of all the items we recovered with each configuration
    merged_list: List[dict] = []

    # Loop over all configurations
    config_id: int
    for config_id in sorted_config_ids:
        # Loop over all items recovered with each configuration
        item: dict
        for item in items_by_config[config_id]:
            # Reject items where we didn't even successfully recover the filename
            if name_key is not None and item[name_key] is None:
                continue

            # Check if the item has already been recovered at a previous config setting
            matches_index: Optional[int] = None
            action: Optional[str] = None
            existing_index: int
            existing_item: dict
            for existing_index, existing_item in enumerate(merged_list):
                # ... to match, the filename must be the same
                if name_key is not None and existing_item[name_key] != item[name_key]:
                    continue
                # ... to match, the end time of the new item can't be before the start of the old item
                if end_time(item) < existing_item['start_time'] - timing_margin:
                    continue
                # ... to match, the start time of the new item can't be after the end of the old item
                if item['start_time'] > end_time(existing_item) + timing_margin:
                    continue

                # We have a match
                matches_index = existing_index

                # If this item failed to load successfully, and the previous instance was OK, reject the new item
                if existing_item[qc_key] > item[qc_key]:
                    action = None
                # If this item loaded successfully, and the previous instance didn't, replace previous instance
                elif item[qc_key] > existing_item[qc_key]:
                    action = "replace"
                # If this item recovered at least as many bytes as the previous instance, replace previous instance
                elif item['byte_count_without_error'] >= existing_item['byte_count_without_error']:
                    action = "replace append"
                # Otherwise, simply increment the display of which configurations it was loaded with
                else:
                    action = "append"
                break

            # We have found a new item
            if matches_index is None:
                item['config_ids'] = [config_id]
                merged_list.append(item)
            # We have found a better version of an existing item
            elif action == "replace":
                item['config_ids'] = [config_id]
                merged_list[matches_index] = item
            # We have found another version of an existing item; update list of configurations where we found it
            elif action == "append":
                merged_list[matches_index]['config_ids'].append(config_id)
            # We have found a version of an existing item which is at least as good
            elif action == "replace append":
                item['config_ids'] = merged_list[matches_index]['config_ids'] + [config_id]
                merged_list[matches_index] = item

    # Sort the list of the items we found by start time, to create chronological index of the tape
    merged_list.sort(key=itemgetter('start_time'))

    # Return a list of all the items we recovered
    return merged_list, sorted_config_ids[0]


def config_indicator(config_ids: List[int], config_count: int) -> str:
    """
    Make a string indicating which configurations recovered a particular item from a tape.

    :param config_ids:
        List of the ID numbers of the configurations which recovered this item
    :param config_count:
        The total number of configurations we tried
    :return:
        String with one character for each configuration, e.g. "AB--"
    """
    return "".join(["ABCDEFGH"[config_id] if config_id in config_ids else "-" for config_id in range(config_count)])
