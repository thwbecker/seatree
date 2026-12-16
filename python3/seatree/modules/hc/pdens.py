#!/usr/bin/env python3
#
# display and modify an HC depth-dependent density scaling file
#
# usage: pdens.py [-d density_scaling_file] [-o output_file]
#
# see profile_editor.py; the same editor is used by the HC-Flow
# module's Edit button for the depth-dependent scaling file
#
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from profile_editor import main

if __name__ == '__main__':
    sys.exit(main(2))
