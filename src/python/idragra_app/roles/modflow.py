# src/python/idragra_app/roles/modflow.py
import time
from idragra_app.common.fortran_log import get_fortran_logger

loge, logw, logi = get_fortran_logger()

def main():
    logi("MODFLOW: starting...")

    for day in range(5):
        logi(f"MODFLOW: day {day} step ...")
        time.sleep(0.05)

    logi("MODFLOW: finished.")
    return 0
