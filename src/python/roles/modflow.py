# roles/modflow.py

"""
Compatibility stub for the old file-coupled MODFLOW worker.

MODFLOW now runs in-process through common.modflow_coupler.ModflowCoupler,
called directly by roles.idragra.
"""


def main():
    print("The MODFLOW worker role is obsolete; MODFLOW now runs in-process with IdrAgra.")
    return 2
