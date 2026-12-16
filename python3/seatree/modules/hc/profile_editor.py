#!/usr/bin/env python3
"""
Standalone editor for HC radial profiles: viscosity (mode 1) and
density scaling factors (mode 2). This is the editor of the HC-Flow
module's Edit buttons (manipulate_hc.ManipulateXYData) in a window of
its own, so profiles can be prepared outside the SEATREE GUI.

Mouse: left button drag moves a point, middle button adds a point,
right button removes a point. The thin black line is a reference
profile (visc.sh08 or dscale_sh08.dat).

Called through pvisc.py (viscosity) and pdens.py (density scaling).
"""
import os
import sys
import argparse

here = os.path.dirname(os.path.abspath(__file__))
python_dir = os.path.abspath(os.path.join(here, '..', '..', '..'))
if python_dir not in sys.path:
    sys.path.insert(0, python_dir)

import gi
gi.require_version('Gtk', '4.0')
from gi.repository import Gtk

import matplotlib
from matplotlib.figure import Figure
from matplotlib.backends.backend_gtk4agg import FigureCanvasGTK4Agg as FigureCanvas
from seatree.modules.hc.manipulate_hc import ManipulateXYData

data_dir = os.path.join(python_dir, 'data', 'hc')

# smaller text than the matplotlib default, so that the long axis title
# and the depth labels fit into the window
matplotlib.rcParams['font.size'] = 9

modes = {
    1: {'name': 'viscosity',
        'default_input': os.path.join(data_dir, 'viscosity', 'visc.sh08'),
        'default_output': 'visc.dat'},
    2: {'name': 'density scaling',
        'default_input': os.path.join(data_dir, 'dscale', 'dscale_sh08.dat'),
        'default_output': 'dens.dat'},
}


class ProfileEditor:
    """ window with the matplotlib profile editor and Save, Revert, Quit buttons """

    def __init__(self, app, filename, mode, outfile):
        self.app = app
        self.mode = mode
        self.outfile = outfile

        self.window = Gtk.ApplicationWindow(application=app)
        self.window.set_title("HC %s profile: %s" % (modes[mode]['name'], os.path.basename(filename)))
        self.window.set_default_size(600, 720)

        # the canvas has to exist before the editor, which draws on creation
        # fixed dpi: the GTK 4 backend scales for HiDPI screens itself
        self.figure = Figure(dpi=100, constrained_layout=True)
        self.canvas = FigureCanvas(self.figure)
        self.canvas.set_hexpand(True)
        self.canvas.set_vexpand(True)
        self.mp = ManipulateXYData(filename, mode, self.figure, self)
        self.canvas.mpl_connect('button_press_event', self.mp.on_click)
        self.canvas.mpl_connect('button_release_event', self.mp.on_release)

        self.status = Gtk.Label(label="output file: " + self.outfile)
        self.status.set_xalign(0)

        buttons = Gtk.Box(orientation=Gtk.Orientation.HORIZONTAL, spacing=5)
        buttons.set_homogeneous(True)
        for label, handler in (("Save", self.save), ("Revert", self.revert), ("Quit", self.quit)):
            button = Gtk.Button(label=label)
            button.connect("clicked", handler)
            buttons.append(button)

        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=5)
        box.append(self.canvas)
        box.append(self.status)
        box.append(buttons)
        self.window.set_child(box)
        self.window.present()

    def redraw(self):
        """ called by ManipulateXYData after it changed the plot """
        self.canvas.draw_idle()

    def write_profile(self, outfile):
        """
        write the current profile in HC format (non-dimensional radius
        and viscosity in Pas, or density scaling factor). Unlike
        ManipulateXYData.save_to_file, this leaves the plotted data
        unchanged, so editing can continue after saving.
        """
        radius, value = self.mp.convert_data(self.mode, True, self.mp.datax, self.mp.datay)
        f = open(outfile, 'w')
        for i in range(len(radius)):
            f.write("%8.5f\t%12.7e\n" % (radius[i], value[i]))
        f.close()

    def save(self, widget):
        self.write_profile(self.outfile)
        self.status.set_label("saved to " + os.path.abspath(self.outfile))
        print("saved %s profile to %s" % (modes[self.mode]['name'], self.outfile))

    def revert(self, widget):
        self.mp.reset_data()
        self.status.set_label("reverted to the input profile")

    def quit(self, widget):
        self.window.destroy()


def main(mode, argv=None):
    """ command line entry point; mode 1: viscosity, 2: density scaling """
    info = modes[mode]
    parser = argparse.ArgumentParser(
        description="Display and modify an HC %s profile. Left mouse: move a point, "
                    "middle: add a point, right: remove a point." % info['name'])
    if mode == 1:
        input_flags = ("-v", "--vf", "--viscosity-file")
    else:
        input_flags = ("-d", "--df", "--density-scaling-file")
    parser.add_argument(*input_flags, dest="filename", default=info['default_input'],
                        help="HC %s file to edit (default: %%(default)s)" % info['name'])
    parser.add_argument("-o", "--output", dest="outfile", default=info['default_output'],
                        help="file the Save button writes (default: %(default)s)")
    args = parser.parse_args(argv)

    if not os.path.isfile(args.filename):
        print("%s: %s not found" % (os.path.basename(sys.argv[0]), args.filename))
        return 1
    print("using %s as HC %s profile" % (args.filename, info['name']))

    app = Gtk.Application()
    app.connect("activate", lambda a: ProfileEditor(a, args.filename, mode, args.outfile))
    return app.run([sys.argv[0]])
