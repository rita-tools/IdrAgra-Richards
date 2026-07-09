import xarray as xr
import matplotlib.pyplot as plt

ds = xr.open_dataset("weather.nc")

print(ds)
print()
print(ds["rain"])
print()
print(ds["rain"].isel(time=0))
print()
print(ds["co2_concentration"])

ds["rain"].isel(cell=0).plot()
plt.show()