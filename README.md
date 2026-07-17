# AROMA District Heating System Modelica Implementation

This repository contains a **Modelica implementation of the AROMA district heating system (DHS) model** proposed by Krug et al.

The repository provides a complete dynamic model of the district heating network, including the implementation of the thermal system components and their interactions. The model can be used for simulation, testing, and integration with external simulation and control environments.

The provided Modelica model can also be exported as a **Functional Mock-up Unit (FMU)**, enabling its use in external platforms such as MATLAB, Python, and other FMI-compatible simulation environments.


## Repository structure

## AROMA district heating system model

The file `SimpleDistrictHeating_Aroma_5loads.mo` contains the complete Modelica implementation of the AROMA district heating system.

The model represents a 5-load district heating network, including:
- Heat production components.
- Distribution network dynamics.
- Thermal interactions between system components.
- Five consumer loads.

The implementation allows users to simulate the dynamic behaviour of the district heating system and evaluate control and modelling strategies.

## Functional Mock-up Unit (FMU)

The file `SimpleDistrictHeating.Examples.MultiLoad.Aroma_sim.fmu` is the exported FMU version of the Modelica model.

The FMU can be imported into FMI-compatible simulation environments, including:

- MATLAB/Simulink.
- Python-based simulation frameworks.
- Other Modelica or FMI-compliant tools.
## Usage

### Modelica simulation

Open the file:

