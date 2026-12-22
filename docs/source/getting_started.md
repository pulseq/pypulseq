# Getting started

## Installation

PyPulseq is available on the Python Package Index and can be installed with:

```bash
pip install pypulseq
```

To use the [SigPy](https://sigpy.readthedocs.io/en/latest/) functionality in `make_sigpy_pulse`, install the optional dependency extra:

```bash
pip install pypulseq[sigpy]
```

The latest features and minor bug fixes might not be included in the latest release. The current development version can be installed directly from the `master` branch:

```bash
pip install git+https://github.com/pulseq/pypulseq@master
```

PyPulseq is also available on conda-forge:

```bash
conda install conda-forge::pypulseq
```

## Quickstart: custom pulse sequences

Getting started with pulse sequence design using PyPulseq is simple:

1. Define the system limits in `Opts` and create a `Sequence` object:

   ```python
   import pypulseq as pp

   system = pp.Opts(max_grad=32, grad_unit='mT/m', max_slew=130, slew_unit='mT/m/ms')
   seq = pp.Sequence(system=system)
   ```

2. Design gradient, RF, or ADC pulse sequence events:

   ```python
   Nx, Ny = 256, 256  # matrix size
   fov = 220e-3  # field of view
   delta_k = fov / Nx

   # RF sinc pulse with a 90 degree flip angle
   rf90 = pp.make_sinc_pulse(
       flip_angle=90,
       duration=2e-3,
       system=system,
       slice_thickness=5e-3,
       apodization=0.5,
       time_bw_product=4,
       use='excitation',
   )

   # Frequency encode, trapezoidal event
   gx = pp.make_trapezoid(channel='x', flat_area=Nx * delta_k, flat_time=6.4e-3, system=system)

   # ADC readout
   adc = pp.make_adc(num_samples=Nx, duration=gx.flat_time, delay=gx.rise_time, system=system)
   ```

3. Add these pulse sequence events to the `Sequence` object. One or more events can be executed simultaneously by passing them all to the `add_block()` method. For example, the `gx` and `adc` pulse sequence events need to be executed simultaneously:

   ```python
   seq.add_block(rf90)
   seq.add_block(gx, adc)
   ```

4. Visualize the sequence:

   ```python
   seq.plot()
   ```

5. Generate a `.seq` file to be executed on a real MR scanner:

   ```python
   seq.write('demo.seq')
   ```
