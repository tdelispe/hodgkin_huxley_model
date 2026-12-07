# Hodgkin-Huxley model

Python implementation of the Hodgkin-Huxley model of the action potential in a neuron's axon.

The membrane voltage and the gating variables n, m and h are solved as a system of ordinary differential equations with `scipy.integrate.odeint`. The membrane is stimulated with a 100 µA/cm² current pulse between 2 and 3 ms, and the simulation runs for 30 ms.

## Output

- action potential over time
- limit cycles: voltage against each gating variable
- potassium and sodium channel currents over time
- gating variables over time

## Usage

```sh
pip install -r requirements.txt
python hh_model.py
```

Membrane capacitance, maximum conductances and Nernst potentials have defaults in `values()` and can be changed there, e.g. `values(Cm=2, Ek=-70)`.

## References

- Friedman A., Borisyuk A., Ermentrout B., Terman D. (2005). *Introduction to Neurons*. doi:10.1007/978-3-540-31544-5_1
- Ori H., Marder E., Marom S. (2018). Cellular function given parametric variation in the Hodgkin and Huxley model of excitability. *PNAS* 115(35), E8211–E8218. doi:10.1073/pnas.1808552115
