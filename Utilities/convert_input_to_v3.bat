@echo off

set MAX_LAYER_THICKNESS_MM=1000

echo Script:
echo C:\msys64\home\Soffi\IdrAgra_v3\Utilities\convert_input_to_v3.py
echo.
echo Input:
echo %~1
echo.
echo Output:
echo %~dpn1_v3
echo.

python ^
    "C:\msys64\home\Soffi\IdrAgra_v3\Utilities\convert_input_to_v3.py" ^
    "%~1" ^
    "%~dpn1_v3" ^
    --overwrite ^
    --max-layer2-thickness-mm ^
    %MAX_LAYER_THICKNESS_MM%

pause