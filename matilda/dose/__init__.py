"""Radiation dose delivered by each reduced measurement (plans/radiation_dose.md).

- ``radiation_dose.py``, ``radiation_dose_tables.py``: VENDORED from pyIrena
  (``pyirena/core/``), byte-identical. **Never edit them here**: edit pyIrena's,
  bump its ``__version__``, then run
  ``python ~/GitHub/pyirena/scripts/sync_dose_modules.py --write``.
- ``ion_chamber.py``: flux from the I0 ion-chamber current (Igor
  ``IonChamber3.3.ipf`` port; Matilda-owned).
- ``sample_dose.py``: the adapter that reads a scan file and the reduction's
  T and thickness and returns ``dose_*`` provenance keys (Matilda-owned).

Headless: numpy + h5py; xraydb is imported lazily inside
``radiation_dose_tables``, so a missing xraydb never stops the daemon.
"""

from .sample_dose import (
    add_dose_to_sample,
    compute_dose,
    dose_provenance,
    dose_summary,
    dose_summary_text,
    read_raw_dose_inputs,
)

__all__ = ["add_dose_to_sample", "compute_dose", "dose_provenance", "dose_summary",
           "dose_summary_text", "read_raw_dose_inputs"]
