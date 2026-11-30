astLib requires:

* Python 3.10+
* Astropy 6.1+ - https://www.astropy.org
* Numpy 2.0+ - https://numpy.org
* SciPy 1.13+ - https://scipy.org
* Matplotlib 3.8.4+ - https://matplotlib.org

These are installed automatically by ``pip`` if they are not already present.

astLib includes a C extension (PyWCSTools), which is compiled during installation, so a C
compiler is also needed (e.g., ``gcc`` on Linux, or the Xcode Command Line Tools on macOS).

You can install astLib via pip, ideally inside a virtual environment:

.. code-block::

   python -m venv astlib-env
   source astlib-env/bin/activate
   pip install astLib

or into an existing conda environment:

.. code-block::

   pip install astLib

To install the latest development version from the source code instead:

.. code-block::

   git clone https://github.com/mattyowl/astLib.git
   cd astLib
   pip install .
