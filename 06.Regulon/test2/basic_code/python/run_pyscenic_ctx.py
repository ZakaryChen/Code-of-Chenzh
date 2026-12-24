#!/usr/bin/env python
"""Run pySCENIC ctx with compatibility shims for ctxcore 0.2.0.

pySCENIC 0.12.1 still reads ``transcription_factor`` and ``context`` from
GMT-loaded GeneSignature objects, while ctxcore 0.2.0 defines those fields
only on Regulon.  Patch the in-memory class so the external environment does
not need to be modified.
"""

import sys

from ctxcore.genesig import GeneSignature


if not hasattr(GeneSignature, "transcription_factor"):
    GeneSignature.transcription_factor = property(
        lambda self: self.name.partition("(")[0]
    )

if not hasattr(GeneSignature, "context"):
    GeneSignature.context = property(lambda self: frozenset())


def main():
    from pyscenic.cli.pyscenic import main as pyscenic_main

    return pyscenic_main(sys.argv[1:])


if __name__ == "__main__":
    sys.exit(main())
