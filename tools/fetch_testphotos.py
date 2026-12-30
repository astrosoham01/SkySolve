"""Downloads the eight photos used by the tests (about 20 MB). They are not part of this repository.

Credits: summer_triangle, scorpius, ursa_major_minor: Akira Fujii (via ESA/Hubble). orion_over_alma: ESO/A. Russell.
pleiades, andromeda: ESO/S. Brunier. around_m83: ESO, Digitized Sky Survey 2, acknowledgement Davide De Martin.
ngc253: ESO/INAF-VST, acknowledgement A. Grado/L. Limatola/INAF-Capodimonte Observatory.
"""
import os

from fetch_catalogs import fetch

HUBBLE = "https://cdn.esahubble.org/archives/images/"
ESO = "https://cdn.eso.org/images/"
FILES = {
    "summer_triangle.jpg": HUBBLE + "publicationjpg/heic0807c.jpg",
    "scorpius.jpg": HUBBLE + "large/heic0211e.jpg",
    "ursa_major_minor.jpg": HUBBLE + "large/heic0710l.jpg",
    "orion_over_alma.jpg": ESO + "publicationjpg/potw1233a.jpg",
    "pleiades.jpg": ESO + "large/b11.jpg",
    "andromeda.jpg": ESO + "large/b07.jpg",
    "around_m83.jpg": ESO + "publicationjpg/eso1020d.jpg",
    "ngc253.jpg": ESO + "publicationjpg/eso1152a.jpg",
}

if __name__ == "__main__":
    fetch(FILES, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "testphotos"))
