"""Entry point:  python -m xrdlive [FOLDER] [--poll S] [--depth N] [--phases FILE]"""
import argparse
import sys


def main(argv=None):
    ap = argparse.ArgumentParser(prog="xrdlive", description="Live viewer for integrated XRD scans")
    ap.add_argument("folder", nargs="?", help="experiment folder to watch (several separated by ';'), or a .zip")
    ap.add_argument("--poll", type=float, default=None, help="poll interval in seconds (default: last used, 3)")
    ap.add_argument("--depth", type=int, default=None, help="how many subfolder levels to search (default 4)")
    ap.add_argument("--phases", default=None, help="phase database JSON (default: xrdlive/phases.json)")
    a = ap.parse_args(argv)

    from PySide6 import QtWidgets
    from .gui import MainWindow

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv)
    app.setApplicationName("xrdlive")
    w = MainWindow(a.folder, a.poll, a.depth, a.phases)
    w.show()
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
