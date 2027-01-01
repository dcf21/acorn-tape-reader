#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# acorn_tape_parse.py
#
# This Python script extracts binary files from WAV recordings of audio
# cassette tapes recorded by 8-bit Acorn computers, including the BBC
# Micro, Acorn Electron, BBC Master and Acorn Atom computers. It can also
# produce UEF tape images for use in emulators such as BeebEm or JSBeeb.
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
This Python script extracts binary files from WAV recordings of audio cassette tapes recorded by 8-bit Acorn
computers, including the BBC Micro, Acorn Electron, BBC Master and Acorn Atom computers. It can also produce UEF tape
images for use in emulators such as BeebEm, JSBeeb or Atomulator.

This script was used by the author to recover all the Acorn tapes archived on the website
<https://files.dcford.org.uk/>.

By default, this script simply converts a WAV recording into UEF format, and exports all the files to a specified
output directory, together with a textual summary of the metadata associated with each file (load address, etc.).
If a more sophisticated export is required, it is simple to call the <WavAcornFileSearch> class from an external
script to perform other actions on the files found.

Usage:

* Any bit rate is supported, but >= 44.1kHz is recommended. Both mono and stereo recordings are accepted, but stereo
is recommended, and the best channel will automatically be selected -- very often one channel is (much) less noisy
than the other.

* By default, this script assumes the tape was recorded by a BBC Micro at 1200 baud, as used by almost all software. Use
the switch <--machine atom> to read Acorn Atom tapes, which use 300 baud and a different header format.

* The BBC Micro also had a rarely-used 300 baud setting, which can be selected with the switch <--baud-rate 300>. This
combines the 300 baud decoder used for Atom tapes with the BBC Micro's header format. The author has no recordings of
such tapes, and so this combination has only been tested on synthetic data.

References:

The author used the following webpages to figure out how to decode the waveform on Acorn tapes:
https://beebwiki.mdfs.net/Acorn_cassette_format (which also describes the format used by the Acorn Atom)

CRC checksum calculation: https://beebwiki.mdfs.net/CRC-16
"""

import argparse
import copy
import itertools
import logging
import os
import re

from typing import Callable, Dict, List, Optional, Tuple

from constants import ascii
from tape_parse_utilities import config_indicator, merge_recovered_items
from uef_file_builder import UefFileBuilder
from wav_file_reader import WavFileReader

from archive_helpers.logging_config import configure_logging


class WavAcornFileSearch:
    """
    Class to extract files from WAV recordings of tapes saved by 8-bit Acorn computers (e.g. the BBC Micro).
    """

    def __init__(self, input_filename: Optional[str], relative_speed: float,
                 machine: str = 'bbc', baud_rate: Optional[int] = None) -> None:
        """
        Extract files from WAV recordings of tapes saved by 8-bit Acorn computers (e.g. the BBC Micro).

        :param input_filename:
            Filename of the wav file to process
        :param relative_speed:
            Assume tape runs at a given fraction of normal speed (0.95 speeds up tape by 5%)
        :param machine:
            The machine that the tape is targeted for, which determines the format of the block headers. Options: bbc
            (also used by the Acorn Electron and BBC Master), atom.
        :param baud_rate:
            The baud rate of the tape, either 300 or 1200. By default, use the normal baud rate for <machine>.
        :return:
        """

        # Input settings
        self.input_filename: Optional[str] = input_filename
        self.machine: str = machine
        self.baud_rate: int = baud_rate if baud_rate is not None else (300 if machine == 'atom' else 1200)

        assert self.machine in ('bbc', 'atom'), "Unknown machine <{}>".format(self.machine)
        assert self.baud_rate in (300, 1200), "Unsupported baud rate <{}>".format(self.baud_rate)

        # Open wav file
        self.wav_file: WavFileReader = WavFileReader(input_filename=self.input_filename,
                                                     min_wave_amplitude_fraction=0.03)

        # Place-holder for the list of data blocks extracted from this WAV file. This pulse list can be used to
        # generate a UEF file, after called <search_wav_file>
        self.best_block_list: List[Dict] = []

        # All the phase positions we use to count wave cycles
        # These represent counting downward zero crossings, wave peaks, upward zero crossings, and wave troughs.
        self.all_phases: Tuple = (0, 90, 180, 270)

        # List of (channel, phase) configurations
        self.all_configs: List[Tuple[int, int]] = list(itertools.product(range(self.wav_file.channels),
                                                                         self.all_phases))

        # Set search settings

        # Maximum fractional variance of tone frequencies from 1200/2400 Hz
        self.frequency_max_variance: float = 0.25

        # User's estimated relative speed of tape to nominal
        self.relative_speed: float = relative_speed

        # Header tone frequency / Hz
        self.header_frequency: float = 2400 * relative_speed

        # samples per header cycle
        self.header_period_cycles: float = self.wav_file.sampling_frequency / self.header_frequency

    def search_wav_file(self) -> List[dict]:
        """
        Main entry point for searching for files from a wav recording of an Acorn computer tape.

        :return:
            List of file objects recovered
        """

        # Build a dictionary of all the file objects we recover with each configuration
        files_recovered_by_config: Dict[int, List[dict]] = {}
        blocks_recovered_by_config: Dict[int, List[dict]] = {}

        # Search for files at each phase in turn
        config_id: int
        channel: int
        phase: int
        for config_id, (channel, phase) in enumerate(self.all_configs):
            logging.debug("Searching channel {:d} at phase {:d}".format(channel, phase))
            self.wav_file.select_channel(channel=channel)
            self.wav_file.apply_high_pass_filter(cutoff=250)  # Apply high-pass filter
            x: tuple = self.search_for_files(phase=phase)
            files_recovered_by_config[config_id] = x[0]
            blocks_recovered_by_config[config_id] = x[1]

        # Merge the file lists we recovered with each configuration
        merged_file_list: List[dict]
        best_config_id: int
        merged_file_list, best_config_id = merge_recovered_items(
            items_by_config=files_recovered_by_config, qc_key='is_ok', timing_margin=0.25,
            end_time=lambda item: item['final_block']['block_end_time'], name_key='filename')

        # Store the best list of data blocks - which we may use later to generate a UEF file using <self.write_uef_file>
        self.best_block_list = blocks_recovered_by_config[best_config_id]

        # Return a list of all the file objects we recovered
        return merged_file_list

    def search_for_files(self, phase: int) -> Tuple[List[dict], List[dict]]:
        """
        Search for files in a WAV audio stream, by counting wave cycles at a particular phase position in the wave
        cycle. Different tapes load better at different phase positions, due to the differing analogue audio
        chain the signal has traversed, which can introduce phase shifts. To maximise the number of files
        recovered, it is best to try all possibilities in turn.

        :param phase:
            The phase position in the wave cycle, in degrees, at which to measure the start of each cycle. Must be
            one of the values in <self.all_phases>.
        :return:
            Tuple containing [List of file objects, List of data blocks]
        """

        # Check we're searching at a valid phase position
        assert phase in self.all_phases

        # Fetch a list of wave cycles in the wav audio stream, measuring the start of each cycle at one of four
        # phase positions
        wave_cycle_times: List[float] = self.wav_file.fetch_wave_cycle_times(
            phase=phase, bracket_window=int(self.header_period_cycles))

        # Make a list of pulse times and lengths
        # A pulse is defined as the time interval spanned by a single wave cycle
        pulse_list: List[dict] = self.wav_file.fetch_pulse_list(input_events=wave_cycle_times)

        # Assign a pulse type to each pulse - does it look like 2400 Hz or 1200 Hz, or something else?
        categorised_pulse_list: List[dict] = self._categorise_pulse_list(pulse_list=pulse_list)

        # Extract bits from stream of pulses
        bit_list: List[dict]
        if self.baud_rate == 1200:
            # Ones are represented by two cycles at 2400 Hz; zeros are a single 1200 Hz cycle
            bit_list = self._parse_pulse_list(pulse_list=categorised_pulse_list)
        else:
            # Ones are represented by eight cycles at 2400 Hz; zeros are four cycles at 1200 Hz
            bit_list = self._parse_pulse_list_300_baud(pulse_list=categorised_pulse_list)

        # Extract bytes from stream of bits
        # Each byte comprises 10 bits: 0xxxxxxxx1
        byte_list: List[List[dict]] = self._parse_bit_list(bit_list=bit_list)

        # Extract data blocks (header plus up to 256 bytes) from streams of bytes
        block_list: List[dict]
        if self.machine == 'atom':
            block_list = self._create_block_list_atom(byte_list=byte_list)
        else:
            block_list = self._create_block_list(byte_list=byte_list)

        # Display a summary of all the blocks of data we found on the tape
        # self._summarise_blocks(block_list=block_list)

        # Extract a list of the files on the tape, assembling blocks together
        file_list: List[dict] = self._assemble_files_from_blocks(block_list=block_list)

        # Write debugging output
        self._write_debugging(pulse_list=categorised_pulse_list, bit_list=bit_list, byte_list=byte_list)

        # Return a list of the files we recovered
        return file_list, block_list

    def _categorise_pulse_list(self, pulse_list: List[dict]) -> List[dict]:
        """
        Populate the list of pulses (i.e. wave cycles) in the audio stream, determining whether they seem to be at
        2400 Hz (two cycle of which encodes a binary 1), or at 1200 Hz (which encodes a binary 0).

        :param pulse_list:
            Input list of pulses derived from <fetch_pulse_list>
        :return:
            A list of dictionaries describing the intervals.
        """

        # Minimum duration of a pulse which we categorise as a binary 0 (i.e. 1200 Hz ish)
        min_0: float = 1.0 / (self.header_frequency / 2) / (1 + self.frequency_max_variance)

        # Maximum duration of a pulse which we categorise as a binary 0 (i.e. 1200 Hz ish)
        max_0: float = 1.0 / (self.header_frequency / 2) * (1 + self.frequency_max_variance)

        # Minimum duration of a pulse which we categorise as a binary 1 (i.e. 2400 Hz ish)
        min_1: float = 1.0 / self.header_frequency / (1 + self.frequency_max_variance)

        # Maximum duration of a pulse which we categorise as a binary 1 (i.e. 2400 Hz ish)
        max_1: float = 1.0 / self.header_frequency * (1 + self.frequency_max_variance)

        # Categorise pulses as 0s, 1s, or intermediate length
        # Intermediate-length pulses can arise when frequency shifts mid-cycle
        pulse_types: Dict[str, Dict[str, float]] = {
            '1': {
                'min': min_1,
                'max': max_1
            },
            'i': {
                'min': max_1,
                'max': min_0
            },
            '0': {
                'min': min_0,
                'max': max_0
            }
        }

        # Build a histogram of the number of pulses of each type
        pulse_type_histogram: Dict[str, int] = {'?': 0, '0': 0, 'i': 0, '1': 0}

        # Assign a pulse type categorisation to each wave cycle
        index: int
        item: dict
        for index, item in enumerate(pulse_list):
            pulse_length: float = item['length_sec']
            pulse_type: str = '?'
            for candidate_pulse_type, candidate_pulse_spec in pulse_types.items():
                if candidate_pulse_spec['min'] <= pulse_length <= candidate_pulse_spec['max']:
                    pulse_type = candidate_pulse_type
                    break
            item['type'] = pulse_type
            pulse_type_histogram[pulse_type] += 1

        # Log histogram of the types of pulse
        logging.debug("Pulse type histogram: {}".format(repr(pulse_type_histogram)))

        # Return pulse list with categorisation field added
        return pulse_list

    @staticmethod
    def _parse_pulse_list(pulse_list: List[dict]) -> List[dict]:
        """
        Turn a list of categorised pulses (i.e. wave cycles), into a stream of data bits.

        Zeros are encoded by a single 1200 Hz wave cycle. Ones are encoded by two 2400 Hz wave cycles. If the signal
        switches frequency mid-cycle, then intermediate-length wave cycles may arise. In this case, we make a best
        guess as to what the bits are.

        :param pulse_list:
            List of pulses to parse
        :return:
            A dictionary describing a stream of bits
        """
        # Extract bits from stream of pulses (i.e. wave cycles)
        position: int = 0  # Position counter in the input stream of pulses
        bit_list: List[dict] = []  # List of bits we've extracted
        last_bit: str = '1'  # The last type of bit we extracted (helps decide handling of intermediate-length pulses)
        sequence_length: int = 0  # How many identical bits have we encountered in a row?
        long_sequence: bool = False  # If we record a very long string of 1s, we've probably found a header tone

        # Cycle through the pulses we extracted from the audio stream
        while position < len(pulse_list) - 2:
            # Process pulse sequence
            pulse_time: float = pulse_list[position]['time']

            # Create a string describing the next three pulses
            pulse_sequence: str = "{}{}{}".format(pulse_list[position]['type'],
                                                  pulse_list[position + 1]['type'],
                                                  pulse_list[position + 2]['type'])

            # Skip over very long sequences (more than 20 wave cycles) of identical bits
            # These are probably a header tone. They never arise in real data, as all bytes are prefixed with a zero
            # and suffixed with a one.
            if sequence_length > 20 and pulse_sequence[0] == last_bit:
                long_sequence = True
                position += 1
                continue

            # Infer most likely next bit based on previous bit and the next few wave cycles
            if long_sequence and pulse_sequence[0] in (1, 'i'):
                new_bit: str = '1'
                advance_by: int = 1
            elif pulse_sequence[0] == '0':
                new_bit = '0'
                advance_by = 1
            elif pulse_sequence[0:2] in ('11', '1i'):
                new_bit = '1'
                advance_by = 2
            elif last_bit == '0' and pulse_sequence[0] == 'i':
                new_bit = '0'
                advance_by = 1
            else:
                # Invalid pulse sequence; step through pulses until we get a valid pair
                new_bit = '?'
                advance_by = 1

            # Update counter of how many identical bits we have found in succession
            if new_bit == last_bit:
                sequence_length += 1
            else:
                sequence_length = 0
                long_sequence = False
                last_bit = new_bit

            # Add new bit to the output bit list (including the time where we found it on the tape)
            bit_list.append({
                'time': pulse_time,
                'bit': new_bit
            })

            # Move to the next sample
            position += advance_by

        # Output list of the bits we found
        return bit_list

    def _parse_pulse_list_300_baud(self, pulse_list: List[dict]) -> List[dict]:
        """
        Turn a list of categorised pulses (i.e. wave cycles) into a stream of data bits, for tapes recorded at 300 baud.

        Zeros are encoded by four 1200 Hz wave cycles. Ones are encoded by eight 2400 Hz wave cycles. We count how many
        cycles of the same type we find in a row, and divide by four or eight to work out how many bits they represent.

        :param pulse_list:
            List of pulses to parse
        :return:
            A dictionary describing a stream of bits
        """

        # The number of wave cycles which encode each type of bit
        cycles_per_bit: Dict[str, int] = {'0': 4, '1': 8}

        # The nominal duration of each type of wave cycle / sec
        cycle_length: Dict[str, float] = {'0': 2 / self.header_frequency, '1': 1 / self.header_frequency}

        # Do not output more than this number of identical bits in a row. Longer sequences are header tones, as they
        # never arise in real data, where all bytes are prefixed with a zero and suffixed with a one.
        max_sequence: int = 20

        # Build a list of runs of consecutive wave cycles of the same type
        run_list: List[dict] = []

        def add_to_run(run_type: str, cycles: float, start_time: float, end_time: float) -> None:
            """
            Add some wave cycles to the end of <run_list>, extending the last run if the cycles are of the same type.

            :param run_type:
                The type of the cycles - either '0', '1' or '?'
            :param cycles:
                The number of cycles to add
            :param start_time:
                The start time of the cycles / sec
            :param end_time:
                The end time of the cycles / sec
            :return:
                None
            """
            # If a very short run is sandwiched between two runs of another type, it is a glitch. Merge all three runs.
            if len(run_list) > 1 and run_list[-2]['type'] == run_type and run_type in cycles_per_bit:
                glitch: dict = run_list[-1]
                if glitch['cycles'] < cycles_per_bit.get(glitch['type'], 6) / 2:
                    run_list.pop()
                    run_list[-1]['cycles'] += (glitch['end_time'] - glitch['time']) / cycle_length[run_type]

            # Start a new run, if necessary
            if len(run_list) == 0 or run_list[-1]['type'] != run_type:
                run_list.append({'type': run_type, 'cycles': 0, 'time': start_time, 'end_time': end_time})

            run_list[-1]['cycles'] += cycles
            run_list[-1]['end_time'] = end_time

        # An intermediate-length cycle arises when the frequency shifts mid-cycle. We assign half to each frequency.
        half_cycle_pending: float = 0

        item: dict
        for item in pulse_list:
            pulse_end_time: float = item['time'] + item['length_sec']
            if item['type'] == 'i':
                if len(run_list) > 0:
                    run_list[-1]['cycles'] += 0.5
                    run_list[-1]['end_time'] = pulse_end_time
                half_cycle_pending = 0.5
            else:
                add_to_run(run_type=item['type'], cycles=1 + half_cycle_pending,
                           start_time=item['time'], end_time=pulse_end_time)
                half_cycle_pending = 0

        # Convert runs of wave cycles into bits
        bit_list: List[dict] = []
        run: dict
        for run in run_list:
            bit_count: int = 1
            if run['type'] in cycles_per_bit:
                bit_count = round(run['cycles'] / cycles_per_bit[run['type']])
            bit_duration: float = (run['end_time'] - run['time']) / max(bit_count, 1)

            # If this is a header tone, only output the bits at the end of it
            index: int
            for index in range(max(0, bit_count - max_sequence), bit_count):
                bit_list.append({
                    'time': run['time'] + index * bit_duration,
                    'bit': run['type']
                })

        # Output list of the bits we found
        return bit_list

    @staticmethod
    def _parse_bit_list(bit_list: List[dict]) -> List[List[Dict]]:
        """
        Take a list of the binary bits we found on the tape, into decode them into a stream of bytes. We look for
        strings of eight bits, with a zero beforehand and a one afterwards: <0xxxxxxxx1>. This is how Acorn
        computers encode each byte on the tape.

        :param bit_list:
            List of bits to assemble into bytes
        :return:
            A list of blocks, each comprising a list of bytes, separated by periods when byte-boundary synchronisation
            was lost.
        """
        # Extract bytes from stream of bits
        position: int = 0  # Position counter in the input stream of bits recovered from the audio stream
        synchronised: bool = False  # Have we synchronised to a stream of bytes encoded as <0xxxxxxxx1>?
        bit_count: int = len(bit_list)  # How many binary bits did we find in the audio stream?
        byte_list: List[List[Dict]] = []  # A list of blocks of bytes. We start a new block whenever we lose sync.

        # Now turn stream of bits into a stream of bytes
        while position < bit_count - 9:
            # Are the next two bits of the form <0xxxxxxxx1>?
            if ((bit_list[position]['bit'] == '0') and
                    (bit_list[position + 9]['bit'] == '1') and
                    ('?' not in [i['bit'] for i in bit_list[position + 1:position + 9]])
            ):
                # If yes, then extract the value of this byte, in the range 0-255
                byte_value: int = sum([int(i['bit']) * pow(2, c)
                                       for c, i in enumerate(bit_list[position + 1:position + 9])])

                # If we weren't previously synchronised, then we are now! Start a new block
                if not synchronised:
                    byte_list.append([])
                # Add this byte to the current block of bytes
                byte_list[-1].append({
                    'time': bit_list[position]['time'],
                    'byte': byte_value
                })
                synchronised = True
                # Advance by 10 bits
                position += 10
            else:
                # If we didn't get a valid byte, then we've lost synchronisation
                synchronised = False
                position += 1

        # Output list of blocks of bytes
        return byte_list

    @staticmethod
    def _blank_block_info(block_bytes: List[dict]) -> dict:
        """
        Create a template data structure to describe an Acorn data block we have found.

        :param block_bytes:
            The list of bytes which comprise the block
        :return:
            A dictionary, with all the metadata fields unpopulated
        """
        return {
            'block_bytes': block_bytes,  # List of bytes of data, each described by a dictionary
            'block_start_time': block_bytes[0]['time'],  # Start time of the block on the tape (sec)
            'block_end_time': block_bytes[-1]['time'],  # End time of the block on the tape (sec)
            'header_pos_start': 0,  # The byte position in the block where the block header starts
            'header_pos_load_addr': 0,  # The byte position in the block where the load address was found
            'header_pos_end': 0,  # The byte position in the block where the block header ends
            'data_pos_start': 0,  # The byte position in the block where the data payload starts
            'data_pos_end': 0,  # The byte position in the block where the data payload ends
            'filename': '',  # The filename given in the block header
            'load_addr': 0,  # The 32-bit load address given in the block header
            'exec_addr': 0,  # The 32-bit execution address given in the block header
            'block_number': 0,  # The 16-bit block number given in the block header
            'data_length': 0,  # The 16-bit number of bytes in the block
            'block_flag': 0,  # The 8-bit block flags, as given in the header.
            'is_final_block': False,  # Boolean flag indicating whether this is the last block of a file
            'next_addr': 0,  # The 32-bit address of the next block, given in the block header
            'header_crc': 0,  # The header CRC (i.e. checksum) as stated on the tape
            'data_payload': [],  # The string of bytes that comprise the data payload
            'data_crc': 0,  # The data CRC (i.e. checksum) as stated on the tape
            'error': ''  # String message indicating any errors we encountered
        }

    @staticmethod
    def _create_block_list(byte_list: List[List[Dict]]) -> List[dict]:
        """
        Turn a stream of bytes recovered from the audio stream into a list of Acorn data blocks. An Acorn data block
        contains a header and up to 256 bytes of data.

        :param byte_list:
            Stream of bytes to extract block information from
        :return:
            A dictionary describing the Acorn data blocks that we recovered
        """
        # Create a list of Acorn data blocks
        block_list: List[dict] = []

        # Loop over each contiguous block of bytes we recovered
        block_bytes: List[dict]
        for block_bytes in byte_list:
            # Check this block has at least some bytes
            if len(block_bytes) < 3:
                continue

            # Create data structure to describe the Acorn data block we have found
            block_info: dict = WavAcornFileSearch._blank_block_info(block_bytes=block_bytes)
            block_list.append(block_info)

            # Check header has enough bytes, and starts with the magic byte &2A
            if block_bytes[0]['byte'] != 0x2A:
                block_info['error'] = "Wrong start byte"
                continue
            if len(block_bytes) < 21:
                block_info['error'] = "Header truncated ({:d} bytes)".format(len(block_bytes))
                continue

            # Extract filename from the header
            char_byte: int
            for char_byte in [block_bytes[i]['byte'] for i in range(1, 12)]:
                if char_byte == 0:
                    break
                block_info['filename'] += ascii[char_byte]
            if len(block_info['filename']) > 10:
                block_info['error'] = "Filename too long ({:d} chars)".format(len(block_info['filename']))
                continue

            # Check header has enough bytes
            if len(block_bytes) < 21 + len(block_info['filename']):
                block_info['error'] = "Header truncated ({:d} bytes)".format(len(block_bytes))
                continue
            block_info['header_pos_start'] = 1
            block_info['header_pos_load_addr'] = 2 + len(block_info['filename'])
            block_info['header_pos_end'] = 21 + len(block_info['filename'])

            # Read all the fields from the header
            # This assumes the header format used by the BBC Micro, also used by the Acorn Electron and BBC Master
            # Acorn Atom tapes are read by <_create_block_list_atom>
            l: int = block_info['header_pos_load_addr']
            read_int: Callable = WavAcornFileSearch._read_int_from_bytes
            block_info['load_addr'] = read_int(input_bytes=block_bytes, start=l, byte_count=4)
            block_info['exec_addr'] = read_int(input_bytes=block_bytes, start=l + 4, byte_count=4)
            block_info['block_number'] = read_int(input_bytes=block_bytes, start=l + 8, byte_count=2)
            block_info['data_length'] = read_int(input_bytes=block_bytes, start=l + 10, byte_count=2)
            block_info['block_flag'] = read_int(input_bytes=block_bytes, start=l + 12, byte_count=1)
            block_info['is_final_block'] = bool(block_info['block_flag'] & 0x80)
            block_info['next_addr'] = read_int(input_bytes=block_bytes, start=l + 13, byte_count=4)
            block_info['header_crc'] = read_int(input_bytes=block_bytes, start=l + 17, byte_count=2)

            # Check CRC (i.e. 16-bit checksum) of the block header
            calculated_header_crc: int = WavAcornFileSearch._calculate_crc(input_bytes=block_bytes,
                                                                           start=block_info['header_pos_start'],
                                                                           end=block_info['header_pos_end'] - 2)
            if calculated_header_crc != block_info['header_crc']:
                block_info['error'] = "Header CRC fail: computed {:04X}; tape says {:04X}".format(
                    calculated_header_crc, block_info['header_crc'])
                continue

            # Check block length matches the number of bytes the header told us to expect
            block_info['data_pos_start'] = block_info['header_pos_end']
            block_info['data_pos_end'] = block_info['data_pos_start'] + block_info['data_length']
            block_expected_length = block_info['data_pos_end'] + 2
            if len(block_bytes) != block_expected_length:
                block_info['error'] = "Expected {:04X} bytes; got {:04X} bytes".format(block_expected_length,
                                                                                       len(block_bytes))
                continue

            # Add data payload to the dictionary describing this Acorn data block
            block_info['data_payload'] = block_bytes[block_info['data_pos_start']:block_info['data_pos_end']]

            # Check CRC (i.e. 16-bit checksum) of the data payload
            block_info['data_crc'] = read_int(input_bytes=block_bytes,
                                              start=block_info['data_pos_end'],
                                              byte_count=2)
            calculated_data_crc: int = WavAcornFileSearch._calculate_crc(input_bytes=block_bytes,
                                                                         start=block_info['data_pos_start'],
                                                                         end=block_info['data_pos_end'])
            if calculated_data_crc != block_info['data_crc']:
                block_info['error'] = "Data CRC fail: computed {:04X}; tape says {:04X}".format(
                    calculated_data_crc, block_info['data_crc'])
                continue

        # Output list of Acorn data blocks
        return block_list

    @staticmethod
    def _create_block_list_atom(byte_list: List[List[Dict]]) -> List[dict]:
        """
        Turn a stream of bytes recovered from the audio stream into a list of Acorn Atom data blocks. An Atom data block
        contains a header, a short period of header tone, up to 256 bytes of data, and a checksum. The header tone in
        the middle means that the header and the data are found in separate contiguous blocks of bytes.

        :param byte_list:
            Stream of bytes to extract block information from
        :return:
            A dictionary describing the Acorn data blocks that we recovered, in the same format as returned by
            <_create_block_list>
        """
        # Atom blocks start with this string of four synchronisation bytes
        sync_bytes: List[int] = [0x2A] * 4

        # Atom filenames are terminated by this byte
        filename_terminator: int = 0x0D

        # Create a list of Acorn data blocks
        block_list: List[dict] = []

        # Loop over each contiguous block of bytes we recovered
        position: int = 0
        while position < len(byte_list):
            block_bytes: List[dict] = byte_list[position]
            position += 1

            # Check this block has at least some bytes
            if len(block_bytes) < 3:
                continue

            # Create data structure to describe the Acorn data block we have found
            block_info: dict = WavAcornFileSearch._blank_block_info(block_bytes=block_bytes)
            block_list.append(block_info)

            # Check header starts with the synchronisation bytes
            byte_values: List[int] = [item['byte'] for item in block_bytes]
            if byte_values[0:4] != sync_bytes:
                block_info['error'] = "Wrong start bytes"
                continue

            # Check header has enough bytes
            if filename_terminator not in byte_values:
                block_info['error'] = "Header truncated ({:d} bytes)".format(len(block_bytes))
                continue
            l: int = byte_values.index(filename_terminator) + 1
            if len(block_bytes) < l + 8:
                block_info['error'] = "Header truncated ({:d} bytes)".format(len(block_bytes))
                continue

            # Extract filename from the header
            block_info['filename'] = "".join([ascii[char_byte] for char_byte in byte_values[4:l - 1]])
            block_info['header_pos_start'] = 4
            block_info['header_pos_load_addr'] = l + 6
            block_info['header_pos_end'] = l + 8

            # Read all the fields from the header. Unlike the BBC Micro, integers have the most significant byte first.
            block_info['block_flag'] = byte_values[l]
            block_info['block_number'] = byte_values[l + 1] * 256 + byte_values[l + 2]
            block_info['exec_addr'] = byte_values[l + 4] * 256 + byte_values[l + 5]
            block_info['load_addr'] = byte_values[l + 6] * 256 + byte_values[l + 7]

            # Bit 7 of the block flag is clear in the final block of a file; bit 6 is set if the block contains data
            block_info['is_final_block'] = not (block_info['block_flag'] & 0x80)
            if block_info['block_flag'] & 0x40:
                block_info['data_length'] = byte_values[l + 3] + 1

            # The data payload, followed by a one-byte checksum, is in the next contiguous block of bytes
            block_info['data_pos_start'] = block_info['header_pos_end']
            block_info['data_pos_end'] = block_info['data_pos_start'] + block_info['data_length']
            block_expected_length: int = block_info['data_pos_end'] + 1
            if (len(block_bytes) < block_expected_length and position < len(byte_list) and
                    [item['byte'] for item in byte_list[position][0:4]] != sync_bytes):
                block_bytes = block_bytes + byte_list[position]
                block_info['block_bytes'] = block_bytes
                block_info['block_end_time'] = block_bytes[-1]['time']
                position += 1

            # Check block length matches the number of bytes the header told us to expect
            if len(block_bytes) != block_expected_length:
                block_info['error'] = "Expected {:04X} bytes; got {:04X} bytes".format(block_expected_length,
                                                                                       len(block_bytes))
                continue

            # Add data payload to the dictionary describing this Acorn data block
            block_info['data_payload'] = block_bytes[block_info['data_pos_start']:block_info['data_pos_end']]

            # Check the checksum, which is the sum of all the bytes in the header and the data payload
            block_info['data_crc'] = block_bytes[block_info['data_pos_end']]['byte']
            calculated_checksum: int = sum([item['byte'] for item in block_bytes[:block_info['data_pos_end']]]) & 0xFF
            if calculated_checksum != block_info['data_crc']:
                block_info['error'] = "Checksum fail: computed {:02X}; tape says {:02X}".format(
                    calculated_checksum, block_info['data_crc'])
                continue

        # Output list of Acorn data blocks
        return block_list

    @staticmethod
    def _read_int_from_bytes(input_bytes: List[dict], start: int, byte_count: int) -> int:
        """
        Read an unsigned integer from a stream of bytes, with the least significant byte stored first.

        :param input_bytes:
            The input stream of bytes (each being stored as a dictionary, with the byte value stored with the key
            'byte')
        :param start:
            The position of the first byte of the integer in the byte stream
        :param byte_count:
            The number of bytes comprising the integer to be read (we can read unsigned ints of arbitrary bit widths)
        :return:
            Unsigned integer value
        """

        return sum([i['byte'] * pow(256, c) for c, i in
                    enumerate(input_bytes[start:start + byte_count])])

    @staticmethod
    def _calculate_crc(input_bytes: List[dict], start: int, end: int) -> int:
        """
        Calculate a 16-bit CRC (i.e. checksum used on Acorn tapes) for a string of bytes.

        :param input_bytes:
            The input stream of bytes
        :param start:
            The position of the first byte to checksum
        :param end:
            The position of the last byte to checksum
        :return:
            16-bit checksum value
        """

        # Initialise the cyclic-redundancy check
        crc: int = 0
        poly: int = 0x1021

        # Loop over bytes
        for byte in input_bytes[start:end]:
            crc = crc ^ (byte['byte'] << 8)  # Fetch byte from memory, XOR into CRC top byte
            for i in range(8):  # Prepare to rotate 8 bits
                crc = crc << 1  # rotate
                if crc & 0x10000:  # bit 15 was set (now bit 16)...
                    crc = (crc ^ poly) & 0xFFFF  # XOR with XMODEM polynomic, and ensure CRC remains 16-bit value

        # Swap bytes around
        crc = ((crc & 0xFF) << 8) + ((crc & 0xFF00) >> 8)

        return crc  # Return updated CRC

    @staticmethod
    def summarise_blocks(block_list: List[dict]) -> None:
        """
        Display human-readable summary information about the Acorn data blocks we found on the tape.

        :param block_list:
            The list of block descriptors we found on the tape
        :return:
            None
        """

        block: dict
        for block in block_list:
            logging.info("[{:10.5f}] [{:50s}] [{:10s}] {:04X} {:04X} {:02X} {:08X} {:08X} {:08X}".format(
                block['block_start_time'], block['error'], block['filename'],
                block['block_number'], block['data_length'], block['block_flag'],
                block['load_addr'], block['exec_addr'], block['next_addr']
            ))

    @staticmethod
    def _assemble_files_from_blocks(block_list: List[dict]) -> List[dict]:
        """
        Extract a list of the files we found on the tape, assembling together all the contiguous streams of Acorn
        data blocks which have the same filename and consecutive block numbers.

        :param block_list:
            The list of Acorn block descriptors we found on the tape
        :return:
            List of dictionaries describing the files we have found
        """

        # Start compiling a list of all the files we found on the tape
        output: List[dict] = []

        # Dictionary used to describe each file we find on the tape
        blank_file_descriptor: dict = {
            'filename': None,
            'data': [],
            'start_time': None,
            'byte_count': 0,
            'byte_count_without_error': 0,
            'missed_blocks': [],
            'error_blocks': [],
            'first_block': None,
            'final_block': None,
            'message': '',
            'is_ok': False,
            'config_ids': []
        }

        # Start off with a null descriptor that we use to describe the file we're currently reading
        current_file_info: dict = copy.deepcopy(blank_file_descriptor)

        # At the end of reading each file, check through the blocks we found and write a status message about
        # whether the file was read successfully, and in its entirety
        def populate_current_file_status_message() -> None:
            """
            Write a status message into <current_file_info> describing whether the file was read successfully, and in
            its entirety, and set its <is_ok> quality-control flag.

            :return:
                None
            """
            if current_file_info['filename'] is not None:
                # Did the header of the last block we found indicate that it was the final block of the file?
                final_block_flag: bool = current_file_info['final_block']['is_final_block']

                # A file is deemed OK if the first block is 00, the last block is flagged, and no blocks are missing
                is_ok: bool = ((not current_file_info['missed_blocks']) and
                               (not current_file_info['error_blocks']) and
                               (current_file_info['first_block']['block_number'] == 0) and
                               final_block_flag)

                # Start writing a status message for this file
                message: str = ""
                # Case 1: partial file with beginning and end missing
                if (current_file_info['first_block']['block_number'] > 0) and not final_block_flag:
                    message += " Blocks {:04X} - {:04X} only.".format(current_file_info['first_block']['block_number'],
                                                                      current_file_info['final_block']['block_number'])
                # Case 2: partial file with beginning missing
                elif current_file_info['first_block']['block_number'] > 0:
                    message += " From block {:04X} only.".format(current_file_info['first_block']['block_number'])
                # Case 3: partial file with the end missing
                elif not final_block_flag:
                    message += " Truncated at block {:04X}.".format(current_file_info['final_block']['block_number'])
                # Case 4: Beginning and end of the file were present
                else:
                    message += " Last block {:04X} complete.".format(current_file_info['final_block']['block_number'])

                # Add a report on any missing blocks
                if current_file_info['missed_blocks']:
                    message += " Missing blocks {}.".format(" ".join(["{:02X}".format(i)
                                                                      for i in current_file_info['missed_blocks']]))
                # Add a report on any blocks with read errors
                if current_file_info['error_blocks']:
                    message += " Errors in blocks {}.".format(" ".join(["{:02X}".format(i)
                                                                        for i in current_file_info['error_blocks']]))

                # Update file descriptor dictionary with status message and quality control flag
                current_file_info['message'] = message
                current_file_info['is_ok'] = is_ok

        # Start searching the tape for files
        # Iterate through each data block we found on the tape in turn
        block: dict
        for block in block_list:
            # If this block has a different filename from previous file, then finish reading old file and start new one
            if (block['filename'] != current_file_info['filename']) and not block['error']:
                # Finish reading the old file
                populate_current_file_status_message()
                output.append(current_file_info)
                # Create a new file descriptor and populate it with new file's information
                current_file_info: dict = copy.deepcopy(blank_file_descriptor)
                current_file_info['filename'] = block['filename']
                current_file_info['data'].extend([i['byte'] for i in block['data_payload']])
                current_file_info['start_time'] = block['block_start_time']
                current_file_info['byte_count'] = block['data_length']
                current_file_info['byte_count_without_error'] = block['data_length'] if not block['error'] else 0
                current_file_info['first_block'] = block
                current_file_info['final_block'] = block
            # We have another block of the file we're already reading
            elif block['filename'] == current_file_info['filename']:
                # Append the new bytes to the file
                current_file_info['data'].extend([i['byte'] for i in block['data_payload']])
                # Is this the next sequential block we were expecting? If not, report missing blocks
                current_file_info['missed_blocks'].extend(range(current_file_info['final_block']['block_number'] + 1,
                                                                block['block_number']))
                current_file_info['byte_count'] += block['data_length']
                if not block['error']:
                    current_file_info['byte_count_without_error'] += block['data_length']
                current_file_info['final_block'] = block
                # If this block failed its CRC check, report an error
                if block['error']:
                    current_file_info['error_blocks'].append(block['block_number'])
            # If the end-of-file block flag is set, then we've finished reading the file, so append it to the output
            if current_file_info['final_block'] is not None and current_file_info['final_block']['is_final_block']:
                populate_current_file_status_message()
                output.append(current_file_info)
                current_file_info = copy.deepcopy(blank_file_descriptor)

        # When we've finished the tape, if we have a partially read file buffered in <current_file_info>, add that to
        # our output now
        populate_current_file_status_message()
        output.append(current_file_info)

        # Return a list of all the files we found on the tape
        return output

    @staticmethod
    def extract_files(file_list: List[dict], output_dir: str) -> None:
        """
        Write the contents of all the files we extracted from the tape into a user-supplied output directory.

        :param file_list:
            The list of files we found on the tape, as returned by <_assemble_files_from_blocks>
        :param output_dir:
            The directory in which to save the output files
        :return:
            None
        """

        # Make sure the output directory exists
        os.makedirs(output_dir, exist_ok=True)

        # Extract each file in turn
        index: int
        item: dict
        for index, item in enumerate(file_list):
            # Create a safe version of the filename, with illegal characters removed, and /s turned into \s
            # Also append an index to the start of the filename, since tapes commonly have multiple files with the
            # same name
            filename_safe: str = ("{:02d}_".format(index) +
                                  re.sub('/', r'\\',
                                         item['filename'].encode('utf-8', errors='replace').decode('utf-8'))
                                  )

            # Turn dots into "_dot_", since we can't save files called "." or ".."
            output_file: str = os.path.join(output_dir, re.sub(r'\.', '_dot_', filename_safe))

            # Create a copy of the file we read
            with open(output_file, "wb") as file_handle:
                new_file_byte_array: bytearray = bytearray(item['data'])
                file_handle.write(new_file_byte_array)

    def summarise_files(self, file_list: List[dict]) -> str:
        """
        Display summary information about the files we found on the tape.

        :param file_list:
            The list of files we found on the tape
        :return:
            String description of the files we found
        """

        # Start building output
        output: str = ""

        # Print column headings
        output += "[{:10s}] [{:10s}] [{:5s}] [{:10s}] {:4s} {:8s} {:8s} {:8s} {:10s} {:s}\n".format(
            "Start/sec", "End/sec", "Stat", "Filename", "Size", "LoadAddr", "ExecAddr", "NextAddr",
            "Phases", "Information"
        )

        # Print information about each file in turn
        file_info: dict
        for file_info in file_list:
            if file_info['filename'] is not None:
                # Write output line
                output += (
                    "[{:10.5f}] [{:10.5f}] [{:5s}] [{:10s}] {:04X} {:08X} {:08X} {:08X} [{:8s}] {:s}\n".format(
                        file_info['start_time'],
                        file_info['final_block']['block_end_time'],
                        " PASS" if file_info['is_ok'] else "*FAIL",
                        file_info['filename'], file_info['byte_count'],
                        file_info['first_block']['load_addr'],
                        file_info['first_block']['exec_addr'],
                        file_info['first_block']['next_addr'],
                        config_indicator(config_ids=file_info['config_ids'], config_count=len(self.all_configs)),
                        file_info['message']
                    ))

        # Return output
        return output

    def write_uef_file(self, filename: str) -> None:
        """
        Write a .uef file representation of the data we found, enabling this tape to be loaded into emulators.

        :param filename:
            Filename of the binary UEF file we should write
        :return:
            None
        """

        if len(self.best_block_list) == 0:
            logging.info("Writing empty .uef file. Did you call <self.search_wav_file> first to parse the tape?")

        # Build UEF file
        uef_writer: UefFileBuilder = UefFileBuilder(machine=self.machine, baud_rate=self.baud_rate)

        # Add data blocks
        current_time: float = 0  # seconds
        for block in self.best_block_list:
            # Add silence before block
            gap: float = max(0.2, block['block_start_time'] - current_time)
            if gap > 2.:
                silence_duration = min(4., gap - 2)
                uef_writer.add_silence(duration=silence_duration)

            # Add header tone before block
            header_duration: float = min(2., gap)
            uef_writer.add_header_tone(duration=header_duration)

            # Add contents of block
            if self.machine == 'atom' and 0 < block['header_pos_end'] < len(block['block_bytes']):
                # Atom tapes have a short period of header tone between the block header and its data payload
                uef_writer.add_data_chunk(byte_list=block['block_bytes'][:block['header_pos_end']])
                uef_writer.add_header_tone(duration=0.5)
                uef_writer.add_data_chunk(byte_list=block['block_bytes'][block['header_pos_end']:])
            else:
                uef_writer.add_data_chunk(byte_list=block['block_bytes'])

            # Update time
            current_time = block['block_end_time']

        # Write UEF file
        uef_writer.write_to_file(filename=filename)

    @staticmethod
    def _write_debugging(pulse_list: List[dict], bit_list: List[dict], byte_list: List[List[dict]]) -> None:
        """
        Write debugging files to </tmp> describing the analysis of this wav file.

        :param pulse_list:
            List of pulses found in file
        :param bit_list:
            List of bits found in file
        :param byte_list:
            List of bytes found in file
        :return:
            None
        """
        # Output a list of all the raw pulses we found on the tape
        with open('/tmp/acorn_pulse_lengths.txt', 'wt') as f:
            f.write("# {:8s} {:10s} {}\n".format("Time/sec", "Length/ms", "Bit_type"))
            item: dict
            for item in pulse_list:
                f.write("{:10.5f} {:10.5f} {}\n".format(item['time'], item['length_sec'] * 1e3, item['type']))

        # Output a list of all the raw bits we found on the tape
        with open('/tmp/acorn_bits.txt', 'wt') as f:
            for item in bit_list:
                bit_time = item['time']
                bit_value = item['bit']
                f.write("[{:10.5f}] {}\n".format(bit_time, bit_value))

        # Output a list of all the raw bytes we found on the tape
        with open('/tmp/acorn_bytes.txt', 'wt') as f:
            block: List[dict]
            for block in byte_list:
                position: int
                byte: dict
                for position, byte in enumerate(block):
                    byte_time = byte['time']
                    byte_value = byte['byte']

                    f.write("[{:10.5f}] {:02X} [{:s}] {:s}\n".format(
                        byte_time, byte_value, ascii[byte_value], "***" if position == 0 else "   "))


# Do it right away if we're run as a script
if __name__ == "__main__":
    # Read input parameters
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',
                        default="/tmp/box01_tape002a_acorn_eu_1992_april.wav",
                        type=str,
                        dest="input_filename",
                        help="Input WAV file to process")
    parser.add_argument('--output',
                        default="/tmp/computer_tape/",
                        type=str,
                        dest="output_directory",
                        help="Directory in which to put the extracted files")
    parser.add_argument('--uef',
                        default="/tmp/my_computer_tape.uef",
                        type=str,
                        dest="output_uef_file",
                        help="Filename for UEF file containing the contents of the tape")
    parser.add_argument('--machine',
                        default="bbc",
                        type=str, choices=('bbc', 'atom'),
                        dest="machine",
                        help="Machine that the tape is targeted for (use 'bbc' for the Acorn Electron and BBC Master)")
    parser.add_argument('--baud-rate',
                        default=None,
                        type=int, choices=(300, 1200),
                        dest="baud_rate",
                        help="Baud rate of the tape (default: 1200 for the BBC Micro; 300 for the Acorn Atom)")
    parser.add_argument('--debug',
                        action='store_true',
                        dest="debug",
                        help="Show full debugging output")
    parser.add_argument('--relative_speed',
                        default=1,
                        type=float,
                        dest="relative_speed",
                        help="Assume tape runs at given fraction of normal speed (0.95 speeds up tape by 5 percent)")
    parser.set_defaults(debug=False)
    args = parser.parse_args()

    # Set up a logging object
    configure_logging(level=logging.DEBUG if args.debug else logging.INFO)
    # logging.debug(__doc__.strip())

    # Open input audio file
    processor: WavAcornFileSearch = WavAcornFileSearch(input_filename=args.input_filename,
                                                       relative_speed=args.relative_speed,
                                                       machine=args.machine, baud_rate=args.baud_rate)

    # Search for Acorn files
    file_list: List[dict] = processor.search_wav_file()

    # Print a summary of the files we found
    file_summary: str = processor.summarise_files(file_list=file_list)
    logging.info(file_summary)

    # Extract the Acorn files we found to output
    processor.extract_files(file_list=file_list, output_dir=args.output_directory)

    # Make UEF file
    if args.output_uef_file:
        processor.write_uef_file(filename=args.output_uef_file)
