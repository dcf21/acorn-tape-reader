# constants.py
# -*- coding: utf-8 -*-
#
# The Python script in this file contains ASCII, Commodore BASIC and Sinclair
# BASIC lookup tables.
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
This file contains lookup tables for the character sets used by Acorn, Commodore and Sinclair computers, as
well as the BASIC tokens used by Commodore BASIC and Sinclair BASIC.

References:

https://www.c64-wiki.com/wiki/BASIC_token
https://en.wikipedia.org/wiki/PETSCII#Commodore_64_control_characters
https://en.wikipedia.org/wiki/ZX_Spectrum_character_set
Sinclair ZX Spectrum BASIC Programming manual, appendix A
"""

from typing import Dict, Tuple

# Commodore display-code lookup table
cbm_display_codes: str = r"""@ABCDEFGHIJKLMNOPQRSTUVWXYZ[£].. !"#$%&'()*+,-./0123456789:;<=>?""" \
                         r"""@abcdefghijklmnopqrstuvwxyz[£]...ABCDEFGHIJKLMNOPQRSTUVWXYZ.....""" \
                         r"""................................................................""" \
                         r"""................................................................"""

# PETSCII lookup table (in uppercase mode)
petscii_upper: str = r"""................................ !"#$%&'()*+,-./0123456789:;<=>?""" \
                     r"""@ABCDEFGHIJKLMNOPQRSTUVWXYZ[£]↑←🭹♠🭲🭸🭷🭶🭺🭱🭴╮╰╯🭼╲╱🭽🭾●🭻♥🭰╭╳○♣🭵♦┼🮌│π◥""" \
                     r"""................................ ▌▄▔▁▏▒▕🮏◤🮇├▗└┐▂┌┴┬┤▎▍🮈🮂🮃▃🭿▖▝┘▘▚""" \
                     r"""🭹♠🭲🭸🭷🭶🭺🭱🭴╮╰╯🭼╲╱🭽🭾●🭻♥🭰╭╳○♣🭵♦┼🮌│π◥ ▌▄▔▁▏▒▕🮏◤🮇├▗└┐▂┌┴┬┤▎▍🮈🮂🮃▃🭿▖▝┘▘π"""

# PETSCII lookup table (in lowercase mode)
petscii_lower: str = r"""................................ !"#$%&'()*+,-./0123456789:;<=>?""" \
                     r"""@abcdefghijklmnopqrstuvwxyz[£]↑←🭹ABCDEFGHIJKLMNOPQRSTUVWXYZ┼🮌│🮖🮘""" \
                     r"""................................ ▌▄▔▁▏▒▕🮏🮙🮇├▗└┐▂┌┴┬┤▎▍🮈🮂🮃▃✓▖▝┘▘▚""" \
                     r"""🭹ABCDEFGHIJKLMNOPQRSTUVWXYZ┼🮌│🮖🮘 ▌▄▔▁▏▒▕🮏🮙🮇├▗└┐▂┌┴┬┤▎▍🮈🮂🮃▃✓▖▝┘▘🮖"""

# PETSCII control characters (C64 with C16 additions)
petscii_ctrl: Dict[int, str] = {
    0x3: "stop", 0x5: "white", 0x8: "shift disable", 0x9: "shift enable", 0xD: "return", 0xE: "text mode",
    0x11: "cursor down", 0x12: "reverse on", 0x13: "home", 0x14: "del",
    0x1B: "esc", 0x1C: "red", 0x1D: "cursor right", 0x1E: "green", 0x1F: "blue",
    0x81: "orange", 0x82: "flash on", 0x83: "run", 0x84: "flash off", 0x85: "f1", 0x86: "f3", 0x87: "f5",
    0x88: "f7", 0x89: "f2", 0x8A: "f4", 0x8B: "f6", 0x8C: "f8", 0x8D: "lf", 0x8E: "graphics mode",
    0x90: "black", 0x91: "cursor up", 0x92: "rev off", 0x93: "clr",
    0x94: "insert", 0x95: "brown", 0x96: "pink", 0x97: "dark gray",
    0x98: "medium gray", 0x99: "light green", 0x9A: "light blue", 0x9B: "light gray",
    0x9C: "purple", 0x9D: "cursor left", 0x9E: "yellow", 0x9F: "cyan",
}

# ASCII lookup table
ascii: str = r"""................................ !"#$%&'()*+,-./0123456789:;<=>?""" \
             r"""@ABCDEFGHIJKLMNOPQRSTUVWXYZ[\]^_`abcdefghijklmnopqrstuvwxyz.....""" \
             r"""................................................................""" \
             r"""................................................................"""

# Commodore BASIC tokens - including all tokens used by BASIC 2.0 (C64), BASIC 3.5 (C16) and BASIC 7.0 (C128)
commodore_basic_tokens: Dict[int, str] = {
    # BASIC 2.0
    0x80: "END",
    0x81: "FOR",
    0x82: "NEXT",
    0x83: "DATA",
    0x84: "INPUT#",
    0x85: "INPUT",
    0x86: "DIM",
    0x87: "READ",
    0x88: "LET",
    0x89: "GOTO",
    0x8A: "RUN",
    0x8B: "IF",
    0x8C: "RESTORE",
    0x8D: "GOSUB",
    0x8E: "RETURN",
    0x8F: "REM",
    0x90: "STOP",
    0x91: "ON",
    0x92: "WAIT",
    0x93: "LOAD",
    0x94: "SAVE",
    0x95: "VERIFY",
    0x96: "DEF",
    0x97: "POKE",
    0x98: "PRINT#",
    0x99: "PRINT",
    0x9A: "CONT",
    0x9B: "LIST",
    0x9C: "CLR",
    0x9D: "CMD",
    0x9E: "SYS",
    0x9F: "OPEN",
    0xA0: "CLOSE",
    0xA1: "GET",
    0xA2: "NEW",
    0xA3: "TAB(",
    0xA4: "TO",
    0xA5: "FN",
    0xA6: "SPC(",
    0xA7: "THEN",
    0xA8: "NOT",
    0xA9: "STEP",
    0xAA: "+",
    0xAB: "-",
    0xAC: "*",
    0xAD: "/",
    0xAE: "^",
    0xAF: "AND",
    0xB0: "OR",
    0xB1: ">",
    0xB2: "=",
    0xB3: "<",
    0xB4: "SGN",
    0xB5: "INT",
    0xB6: "ABS",
    0xB7: "USR",
    0xB8: "FRE",
    0xB9: "POS",
    0xBA: "SQR",
    0xBB: "RND",
    0xBC: "LOG",
    0xBD: "EXP",
    0xBE: "COS",
    0xBF: "SIN",
    0xC0: "TAN",
    0xC1: "ATN",
    0xC2: "PEEK",
    0xC3: "LEN",
    0xC4: "STR$",
    0xC5: "VAL",
    0xC6: "ASC",
    0xC7: "CHR$",
    0xC8: "LEFT$",
    0xC9: "RIGHT$",
    0xCA: "MID$",
    0xCB: "GO",
    # BASIC 3.5 / BASIC 7.0 only
    0xCC: "RGR",
    0xCD: "RCLR",
    0xCE: "RLUM",
    0xCF: "JOY",
    0xD0: "RDOT",
    0xD1: "DEC",
    0xD2: "HEX$",
    0xD3: "ERR",
    0xD4: "INSTR",
    0xD5: "ELSE",
    0xD6: "RESUME",
    0xD7: "TRAP",
    0xD8: "TRON",
    0xD9: "TROFF",
    0xDA: "SOUND",
    0xDB: "VOL",
    0xDC: "AUTO",
    0xDD: "PUDEF",
    0xDE: "GRAPHIC",
    0xDF: "PAINT",
    0xE0: "CHAR",
    0xE1: "BOX",
    0xE2: "CIRCLE",
    0xE3: "GSHAPE",
    0xE4: "SSHAPE",
    0xE5: "DRAW",
    0xE6: "LOCATE",
    0xE7: "COLOR",
    0xE8: "SCNCLR",
    0xE9: "SCALE",
    0xEA: "HELP",
    0xEB: "DO",
    0xEC: "LOOP",
    0xED: "EXIT",
    0xEE: "DIRECTORY",
    0xEF: "DSAVE",
    0xF0: "DLOAD",
    0xF1: "HEADER",
    0xF2: "SCRATCH",
    0xF3: "COLLECT",
    0xF4: "COPY",
    0xF5: "RENAME",
    0xF6: "BACKUP",
    0xF7: "DELETE",
    0xF8: "RENUMBER",
    0xF9: "KEY",
    0xFA: "MONITOR",
    0xFB: "USING",
    0xFC: "UNTIL",
    0xFD: "WHILE"
}

# ZX Spectrum character set lookup table (excluding BASIC tokens and user-defined graphics)
spectrum_chars: str = r"""................................ !"#$%&'()*+,-./0123456789:;<=>?""" \
                      r"""@ABCDEFGHIJKLMNOPQRSTUVWXYZ[\]↑_£abcdefghijklmnopqrstuvwxyz{|}~©""" \
                      r""" ▝▘▀▗▐▚▜▖▞▌▛▄▟▙█................................................""" \
                      r"""................................................................"""

# ZX Spectrum control characters - tuples of (name, number of bytes of parameters that follow)
spectrum_ctrl: Dict[int, Tuple[str, int]] = {
    0x6: ("comma", 0), 0x8: ("cursor left", 0), 0x9: ("cursor right", 0),
    0x10: ("ink", 1), 0x11: ("paper", 1), 0x12: ("flash", 1), 0x13: ("bright", 1), 0x14: ("inverse", 1),
    0x15: ("over", 1), 0x16: ("at", 2), 0x17: ("tab", 2),
}

# ZX Spectrum BASIC tokens. The first two were only added in the 128K machines; 48K machines use these characters for
# user-defined graphics.
spectrum_basic_tokens: Dict[int, str] = {
    0xA3: "SPECTRUM",
    0xA4: "PLAY",
    0xA5: "RND",
    0xA6: "INKEY$",
    0xA7: "PI",
    0xA8: "FN",
    0xA9: "POINT",
    0xAA: "SCREEN$",
    0xAB: "ATTR",
    0xAC: "AT",
    0xAD: "TAB",
    0xAE: "VAL$",
    0xAF: "CODE",
    0xB0: "VAL",
    0xB1: "LEN",
    0xB2: "SIN",
    0xB3: "COS",
    0xB4: "TAN",
    0xB5: "ASN",
    0xB6: "ACS",
    0xB7: "ATN",
    0xB8: "LN",
    0xB9: "EXP",
    0xBA: "INT",
    0xBB: "SQR",
    0xBC: "SGN",
    0xBD: "ABS",
    0xBE: "PEEK",
    0xBF: "IN",
    0xC0: "USR",
    0xC1: "STR$",
    0xC2: "CHR$",
    0xC3: "NOT",
    0xC4: "BIN",
    0xC5: "OR",
    0xC6: "AND",
    0xC7: "<=",
    0xC8: ">=",
    0xC9: "<>",
    0xCA: "LINE",
    0xCB: "THEN",
    0xCC: "TO",
    0xCD: "STEP",
    0xCE: "DEF FN",
    0xCF: "CAT",
    0xD0: "FORMAT",
    0xD1: "MOVE",
    0xD2: "ERASE",
    0xD3: "OPEN #",
    0xD4: "CLOSE #",
    0xD5: "MERGE",
    0xD6: "VERIFY",
    0xD7: "BEEP",
    0xD8: "CIRCLE",
    0xD9: "INK",
    0xDA: "PAPER",
    0xDB: "FLASH",
    0xDC: "BRIGHT",
    0xDD: "INVERSE",
    0xDE: "OVER",
    0xDF: "OUT",
    0xE0: "LPRINT",
    0xE1: "LLIST",
    0xE2: "STOP",
    0xE3: "READ",
    0xE4: "DATA",
    0xE5: "RESTORE",
    0xE6: "NEW",
    0xE7: "BORDER",
    0xE8: "CONTINUE",
    0xE9: "DIM",
    0xEA: "REM",
    0xEB: "FOR",
    0xEC: "GO TO",
    0xED: "GO SUB",
    0xEE: "INPUT",
    0xEF: "LOAD",
    0xF0: "LIST",
    0xF1: "LET",
    0xF2: "PAUSE",
    0xF3: "NEXT",
    0xF4: "POKE",
    0xF5: "PRINT",
    0xF6: "PLOT",
    0xF7: "RUN",
    0xF8: "SAVE",
    0xF9: "RANDOMIZE",
    0xFA: "IF",
    0xFB: "CLS",
    0xFC: "DRAW",
    0xFD: "CLEAR",
    0xFE: "RETURN",
    0xFF: "COPY"
}
