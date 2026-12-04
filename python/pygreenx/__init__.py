from importlib.metadata import version, PackageNotFoundError

try:
    __version__ = version("pygreenx")
except PackageNotFoundError:
    __version__ = "unknown"
