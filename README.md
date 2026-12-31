# acorn_tape_parse.py

This Python script extracts binary files from WAV recordings of audio cassette tapes recorded by 8-bit Acorn computers,
including the BBC Micro, Acorn Electron, BBC Master and Acorn Atom computers. It can also produce UEF tape images for use
in emulators such as BeebEm or JSBeeb.

This script was used by the author to recover all the Acorn tapes archived on the
website <https://files.dcford.org.uk/>.

By default, this script simply converts a WAV recording into UEF format, and exports all the files to a specified output
directory, together with a textual summary of the metadata associated with each file (load address, etc.). If a more
sophisticated export is required, it is simple to call the <WavAcornFileSearch> class from an external script to perform
other actions on the files found.

## Usage

* Any bit rate is supported, but >= 44.1kHz is recommended. Both mono and stereo recordings are accepted, but stereo is
  recommended, and the best channel will automatically be selected -- very often one channel is (much) less noisy than
  the other.

* By default, this script assumes the tape was recorded by a BBC Micro, Electron or Master at 1200 baud, as used by almost
  all software. Use the switch `--machine atom` to read Acorn Atom tapes, which use 300 baud and a different header format.

* The BBC Micro's rarely-used 300 baud setting can be selected with the switch `--baud-rate 300`. The author has no
  recordings of such tapes, and so this has only been tested on synthetic data.

* This script is quite sensitive to low-frequency noise. You may be able to recover more files if you use audio-editing
  software (e.g. Adobe Audition or Audacity) to pass the input audio through a ~100-Hz high-pass filter before calling
  this script.

## Command-line syntax

./acorn_tape_parse.py [-h] [--input INPUT_FILENAME] [--output OUTPUT_DIR] [--uef FILENAME] [--machine {bbc,atom}] [--baud-rate {300,1200}] [--debug] [--relative_speed RELATIVE_SPEED]

### Options:

| Switch                          | Meaning                                                                               |
|---------------------------------|---------------------------------------------------------------------------------------|
| -h, --help                      | Show help message and exit                                                            |
| --input INPUT_FILENAME          | Input WAV file to process                                                             |
| --output OUTPUT_DIR             | Directory in which to put the extracted files                                         |
| --uef FILENAME                  | Filename for output UEF tape image (for use in emulators such as BeebEm / JSBeeb)     |
| --machine {bbc,atom}            | The type of computer which recorded the tape (default bbc)                             |
| --baud-rate {300,1200}          | Baud rate of the tape (default 1200 for the BBC Micro; 300 for the Acorn Atom)        |
| --debug                         | Show full debugging output                                                            |
| --relative_speed RELATIVE_SPEED | Assume tape runs at given fraction of normal speed (0.95 speeds up tape by 5 percent) |

## License

This code is distributed under the Gnu General Public License V3. It is (C) Dominic Ford 2022-2027.

## Author

Dominic Ford - <https://dcford.org.uk/>
