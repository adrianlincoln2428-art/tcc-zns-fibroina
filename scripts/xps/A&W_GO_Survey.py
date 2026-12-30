import numpy as np
import matplotlib.pyplot as plt

x_values = np.array([1350.08, 1349.58, 1349.08, ...,   -8.92,   -9.42,   -9.92])
y_values = np.array([4.790898e+04, 4.927967e+04, 4.825710e+04, ..., 2.037000e+01,
       1.321000e+01, 0.000000e+00])
background = np.array([4.790898e+04, 4.927967e+04, 4.825710e+04, ..., 2.037000e+01,
       1.321000e+01, 0.000000e+00])
envelope = np.array([nan, nan, nan, ..., nan, nan, nan])

plt.figure(figsize=(8, 8))
plt.plot(x_values, envelope, color='black', label='Envelope')
plt.plot(x_values, background, color='gray', linestyle='--', label='Background')
plt.scatter(x_values, y_values, color='black', s=20, label='Raw Data')

plt.xlabel('Binding Energy (eV)')
plt.ylabel('Intensity (CTS)')
plt.title('XPS Spectrum - Survey')
plt.legend(loc='upper left')
plt.xlim(1350.08, -9.92)
plt.tight_layout()
plt.show()
