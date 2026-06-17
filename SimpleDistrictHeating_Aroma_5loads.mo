package SimpleDistricHeating
  extends Modelica.Icons.Package;

  package Interfaces
    extends Modelica.Icons.InterfacesPackage;

    connector FluidPort "Generic fluid port"
      Modelica.Units.SI.Pressure p "Absolute pressure";
      flow Modelica.Units.SI.MassFlowRate m_flow "Mass flow rate";
      stream Modelica.Units.SI.SpecificEnthalpy h_out "Outgoing specific enthalpy";
    end FluidPort;

    connector FluidPortInlet
      extends FluidPort;
      annotation(
        Icon(graphics = {Ellipse(lineColor = {168, 168, 168}, fillColor = {168, 168, 168}, fillPattern = FillPattern.Solid, extent = {{-100, 100}, {100, -100}})}));
    end FluidPortInlet;

    connector FluidPortOutlet
      extends FluidPort;
      annotation(
        Icon(graphics = {Ellipse(lineColor = {168, 168, 168}, fillColor = {168, 168, 168}, fillPattern = FillPattern.Solid, extent = {{-100, 100}, {100, -100}}), Ellipse(lineColor = {255, 255, 255}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-60, 60}, {60, -60}})}));
    end FluidPortOutlet;
  end Interfaces;

  package Components
    extends Modelica.Icons.Package;

    package BaseClass
      extends Modelica.Icons.Package;

      model PlugFlow "Lossless pipe model with spatialDistribution plug flow implementation"
        import SimpleDistricHeating.Media.rho0;
        import SimpleDistricHeating.Media.cp;
        parameter Modelica.Units.SI.Length D "Diameter (assuming a round cross section area)";
        parameter Modelica.Units.SI.Length length(min = 0) "Pipe length";
        parameter Modelica.Units.SI.Length h "Height jump between inlet/outlet, positive upwards";
        parameter Modelica.Units.SI.MassFlowRate m_flow_small "Small mass flow rate for regularization of zero flow";
        parameter Modelica.Units.SI.Temperature T_start_in = 298.15 "Initial temperature in pipe at inlet";
        parameter Modelica.Units.SI.Temperature T_start_out = 298.15 "Initial temperature in pipe at outlet";
        parameter Modelica.Units.SI.PerUnit cf = 0.004 "Constant Fanning factor";
        parameter Modelica.Units.SI.Velocity u_nom = 1 "Nominal fluid velocity";
        final parameter Modelica.Units.SI.Area A = Modelica.Constants.pi*(D/2)^2 "Cross-sectional area of pipe";
        final parameter Modelica.Units.SI.Length omega = Modelica.Constants.pi*D;
        final parameter Modelica.Units.SI.PressureDifference dp_nom = cf/2*rho0*omega*length/A*u_nom^2 "Nominal pressure drop";
        final parameter Modelica.Units.SI.MassFlowRate m_flow_nom = rho0*A*u_nom "Nominal mass flow rate";
        Modelica.Units.SI.Length x "Spatial coordinate for spatialDistribution operator";
        Modelica.Units.SI.Velocity v "Flow velocity of medium in pipe";
        Modelica.Units.SI.VolumeFlowRate V_flow = inlet.m_flow/rho0 "Volume flow rate at inflowing port (positive when flow from port_a to port_b)";
        SimpleDistricHeating.Interfaces.FluidPortInlet inlet annotation(
          Placement(visible = true, transformation(origin = {-100, -2}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-100, -1.77636e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
          Placement(visible = true, transformation(origin = {70, -12}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {100, -1.77636e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      protected
        parameter Modelica.Units.SI.SpecificEnthalpy h_ini_in = cp*T_start_in "For initialization of spatialDistribution inlet";
        parameter Modelica.Units.SI.SpecificEnthalpy h_ini_out = cp*T_start_out "For initialization of spatialDistribution outlet";
      initial equation
        x = 0;
      equation
// Pressure drop due to friction
        inlet.p - outlet.p = rho0*Modelica.Constants.g_n*h + homotopy(cf/2*rho0*omega*length/A*Modelica.Fluid.Utilities.regSquare(v, u_nom*0.05), dp_nom/m_flow_nom*V_flow*rho0);
// Mass balance (no storage)
        inlet.m_flow + outlet.m_flow = 0;
        der(x) = v;
        v = V_flow/A;
        (inlet.h_out, outlet.h_out) = spatialDistribution(inStream(inlet.h_out), inStream(outlet.h_out), x/length, v >= 0, {0.0, 1.0}, {h_ini_in, h_ini_out});
        annotation(
          Icon(graphics = {Rectangle(extent = {{-100, 20}, {100, -20}})}));
      end PlugFlow;

      model DirectionalHeatLossPlufFlowPipe
        import SimpleDistricHeating.Media.cp;
        import SimpleDistricHeating.Media.rho0;
        parameter Modelica.Units.SI.Length D = 0.1 "Diameter of the pipe";
        parameter Modelica.Units.SI.Length dIns = 0.05 "Thickness of pipe insulation";
        parameter Modelica.Units.SI.ThermalConductivity kIns = 0.028 "Heat conductivity of pipe insulation";
        parameter Modelica.Units.SI.SpecificHeatCapacity cPip = 500 "Specific heat of pipe wall material. 2300 for PE, 500 for steel";
        parameter Modelica.Units.SI.Density rhoPip = 8000 "Density of pipe wall material. 930 for PE, 8000 for steel";
        final parameter Real C = rho0*Modelica.Constants.pi*(D/2)^2*cp "Thermal capacity per unit length of pipe";
        final parameter Real R = 1/(kIns*2*Modelica.Constants.pi/Modelica.Math.log((D/2 + dIns)/(D/2))) "Thermal resistance per unit length from fluid to boundary temperature";
        parameter Modelica.Units.SI.MassFlowRate m_flow_nominal "Nominal mass flow rate";
        parameter Modelica.Units.SI.Temperature T_start "Initial output temperature";
        parameter Modelica.Units.SI.Temperature TAmb = 298.15 "Environment temperature";
        final parameter Modelica.Units.SI.Time tau_char = R*C "Characteristic delay time";
        Modelica.Units.SI.HeatFlowRate Q_flow "Heat flowing from the pipe";
        Modelica.Units.SI.Temperature T_a_inflow(start = T_start) "Temperature at port_a for inflowing fluid";
        Modelica.Units.SI.Temperature T_b_outflow(start = T_start) "Temperature at port_b for outflowing fluid";
        SimpleDistricHeating.Interfaces.FluidPortInlet inlet annotation(
          Placement(visible = true, transformation(origin = {-100, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-100, -2.66454e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
          Placement(visible = true, transformation(origin = {100, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {100, -2.66454e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealInput tau(unit = "s") "Time delay at pipe level" annotation(
          Placement(visible = true, transformation(origin = {-98, 84}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {-98, 84}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
      equation
// Mass balance
        inlet.m_flow + outlet.m_flow = 0;
// No pressure drop
        inlet.p - outlet.p = 0;
        inlet.h_out = inStream(outlet.h_out);
        outlet.h_out = cp*T_b_outflow "Calculate enthalpy of output state";
        T_a_inflow = inStream(inlet.h_out)/cp;
// Heat losses
        T_b_outflow = TAmb + (T_a_inflow - TAmb)*Modelica.Math.exp(-tau/tau_char);
        Q_flow = -Modelica.Media.Air.MoistAir.Utilities.spliceFunction(pos = (T_a_inflow - T_b_outflow)*cp, neg = 0, x = inlet.m_flow, deltax = m_flow_nominal/1000)*inlet.m_flow;
        annotation(
          Icon(graphics = {Rectangle(extent = {{-20, 40}, {20, -40}}), Text(origin = {1, 56}, extent = {{-65, 12}, {65, -12}}, textString = "%name")}));
      end DirectionalHeatLossPlufFlowPipe;

      model TimeDelayCompute
        import SimpleDistricHeating.Media.rho0;
        parameter Modelica.Units.SI.Length length "Pipe length";
        parameter Modelica.Units.SI.Length D "Diameter (assuming a round cross section area)";
        parameter Boolean initDelay = false "Initialize delay for a constant m_flow_start if true, otherwise start from 0";
        parameter Modelica.Units.SI.MassFlowRate m_flow_start = 0 "Initialization of mass flow rate to calculate initial time delay";
        parameter Modelica.Units.SI.MassFlowRate m_flow_nominal(min = 0) "Nominal mass flow rate";
        final parameter Modelica.Units.SI.Time t_in_start = if initDelay and abs(m_flow_start) > 1E-10*m_flow_nominal then min(length/m_flow_start*(rho0*D^2/4*Modelica.Constants.pi), 0) else 0 "Initial value of input time at inlet";
        final parameter Modelica.Units.SI.Time t_out_start = if initDelay and abs(m_flow_start) > 1E-10*m_flow_nominal then min(-length/m_flow_start*(rho0*D^2/4*Modelica.Constants.pi), 0) else 0 "Initial value of input time at outlet";
        Modelica.Units.SI.Time time_out_rev "Reverse flow direction output time";
        Modelica.Units.SI.Time time_out_des "Design flow direction output time";
        Real x(start = 0) "Spatial coordinate for spatialDistribution operator";
        Modelica.Units.SI.Frequency u "Normalized fluid velocity (1/s)";
        Modelica.Blocks.Interfaces.RealInput m_flow "Mass flow of fluid" annotation(
          Placement(visible = true, transformation(origin = {-82, 44}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {-82, 44}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealOutput tau "Time delay for design flow direction" annotation(
          Placement(visible = true, transformation(origin = {84, 46}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {93, 43}, extent = {{-19, -19}, {19, 19}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealOutput tau_rev "Time delay for reverse flow" annotation(
          Placement(visible = true, transformation(origin = {84, 46}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {95, -35}, extent = {{-19, -19}, {19, 19}}, rotation = 0)));
      protected
        parameter Modelica.Units.SI.Time t0(fixed = false) "Start time of the simulation";
      initial equation
        x = 0;
        t0 = time;
      equation
        u = m_flow/(rho0*D^2/4*Modelica.Constants.pi)/length;
        der(x) = u;
        (time_out_rev, time_out_des) = spatialDistribution(time, time, x, u >= 0, {0.0, 1.0}, {t0 + t_in_start, t0 + t_out_start});
        tau = time - time_out_des;
        tau_rev = time - time_out_rev;
        annotation(
          Icon(graphics = {Rectangle(origin = {-1, 5}, extent = {{-83, 65}, {83, -65}}), Line(origin = {0, 10}, points = {{-60, -10}, {-20, 50}, {20, -50}, {60, 10}, {60, 10}})}));
      end TimeDelayCompute;
    end BaseClass;

    package Sources
      extends Modelica.Icons.Package;

      model IdealMassFlowSource "Generate a fixed mass flow rate at a temperature given from outside"
        import SimpleDistricHeating.Media.cp;
        Modelica.Blocks.Interfaces.RealInput massFlow "Output mass flow" annotation(
          Placement(visible = true, transformation(origin = {-108, 26}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {-98, 80}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealInput T annotation(
          Placement(visible = true, transformation(origin = {-98, 26}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {-98, 26}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
          Placement(visible = true, transformation(origin = {100, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {100, -1.77636e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      equation
        outlet.m_flow = -massFlow;
        outlet.h_out = cp*T;
        annotation(
          Icon(graphics = {Ellipse(extent = {{-100, 100}, {100, -100}}), Text(origin = {-3, 1}, extent = {{-71, 31}, {71, -31}}, textString = "%name")}));
      end IdealMassFlowSource;

      model MassFlowThrough "Generate a fixed mass flow rate at a temperature given from outside"
        import SimpleDistricHeating.Media.cp;
        Modelica.Blocks.Interfaces.RealInput massFlow "Mass flow through the component" annotation(
          Placement(visible = true, transformation(origin = {-108, 26}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {-60, 52}, extent = {{-20, -20}, {20, 20}}, rotation = -90)));
        SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
          Placement(visible = true, transformation(origin = {100, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {80, -1.77636e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        SimpleDistricHeating.Interfaces.FluidPortInlet inlet annotation(
          Placement(visible = true, transformation(origin = {-100, -2}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-80, -1.77636e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      equation
// Mass Balance
        inlet.m_flow + outlet.m_flow = 0;
        inlet.m_flow = massFlow;
// Energy conservation
        outlet.h_out = inStream(inlet.h_out);
        inlet.h_out = inStream(outlet.h_out);
        annotation(
          Icon(graphics = {Rectangle(extent = {{-80, 40}, {80, -40}}), Polygon(fillColor = {0, 0, 255}, fillPattern = FillPattern.Solid, points = {{-60, -30}, {60, 0}, {-60, 30}, {-60, 30}, {-60, -30}})}));
      end MassFlowThrough;
    end Sources;

    package Sensors
      extends Modelica.Icons.Package;

      model TemperatureSensor "Return Temperature measurement in Celsius, works flow reversal"
        import SimpleDistricHeating.Media.cp;
        SimpleDistricHeating.Interfaces.FluidPortInlet inlet annotation(
          Placement(visible = true, transformation(origin = {-46, -84}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-40, -80}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
          Placement(visible = true, transformation(origin = {0, -84}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {40, -80}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealOutput T annotation(
          Placement(visible = true, transformation(origin = {40, 22}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {40, 20}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
      equation
// Mass Balance
        inlet.m_flow + outlet.m_flow = 0;
// Momentum balance
        inlet.p - outlet.p = 0;
// Energy balance
        inStream(inlet.h_out) = outlet.h_out;
        inlet.h_out = inStream(outlet.h_out);
// Collect temperature
        if inlet.m_flow > 0 then
          T = inStream(inlet.h_out)/cp - 273.15;
        else
          T = inStream(outlet.h_out)/cp - 273.15;
        end if;
        annotation(
          Icon(graphics = {Line(origin = {0, -31.5}, points = {{0, -44.5}, {0, 31.5}, {0, 27.5}}, thickness = 3), Rectangle(origin = {0, 20}, extent = {{-20, -20}, {20, 20}}), Text(origin = {0, 23}, extent = {{-16, 21}, {16, -21}}, textString = "T"), Line(origin = {0, -80}, points = {{-22, 0}, {22, 0}, {22, 0}}, thickness = 3)}));
      end TemperatureSensor;

      model PressureSensor
        Modelica.Blocks.Interfaces.RealOutput P annotation(
          Placement(visible = true, transformation(origin = {40, 22}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {40, 20}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        SimpleDistricHeating.Interfaces.FluidPortInlet inlet annotation(
          Placement(visible = true, transformation(origin = {-46, -84}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {0, -80}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      equation
// Mass balance
        inlet.m_flow = 0;
        inlet.h_out = 0;
        inlet.p = P;
        annotation(
          Icon(graphics = {Rectangle(origin = {0, 20}, extent = {{-20, -20}, {20, 20}}), Text(origin = {0, 23}, extent = {{-16, 21}, {16, -21}}, textString = "P"), Line(origin = {0, -31.5}, points = {{0, -24.5}, {0, 31.5}, {0, 27.5}}, thickness = 3)}));
      end PressureSensor;

      model MassFlowRateSensor
        SimpleDistricHeating.Interfaces.FluidPortInlet inlet annotation(
          Placement(visible = true, transformation(origin = {-46, -84}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-40, -80}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
          Placement(visible = true, transformation(origin = {0, -84}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {40, -80}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealOutput m_flow annotation(
          Placement(visible = true, transformation(origin = {40, 22}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {40, 20}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
      equation
// Mass Balance
        inlet.m_flow + outlet.m_flow = 0;
        m_flow = inlet.m_flow;
// Momentum balance
        inlet.p - outlet.p = 0;
// Energy balance
        inStream(inlet.h_out) = outlet.h_out;
        inlet.h_out = inStream(outlet.h_out);
        annotation(
          Icon(graphics = {Line(origin = {0, -31.5}, points = {{0, -44.5}, {0, 31.5}, {0, 27.5}}, thickness = 3), Rectangle(origin = {0, 20}, extent = {{-20, -20}, {20, 20}}), Text(origin = {0, 23}, extent = {{-16, 21}, {16, -21}}, textString = "M"), Line(origin = {0, -80}, points = {{-22, 0}, {22, 0}, {22, 0}}, thickness = 3)}));
      end MassFlowRateSensor;
    end Sensors;

    package CompositeBlocks
      extends Modelica.Icons.Package;

      model Load
        import SI = Modelica.Units.SI;
        parameter Real Kv(unit = "m3/h") = 3600/1000*10 "Metri Flow Coefficient ";
        parameter Modelica.Units.SI.PerUnit theta_nom = 1 "Nominal valve opening";
        parameter Modelica.Units.SI.PerUnit theta_min = 0.001 "Minimum opening area, avoid no flow condition, default 3mm diameter";
        parameter Modelica.Units.SI.MassFlowRate m_nom = 25 "Peak mass flow rate, for the largest loads";
        parameter Modelica.Units.SI.PressureDifference dp_nom = 4e5 "Pressure drop between supply and return, as imposed by the differential pump";
        SimpleDistricHeating.Interfaces.FluidPortInlet inlet annotation(
          Placement(visible = true, transformation(origin = {-110, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-100, 2.22045e-16}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
          Placement(visible = true, transformation(origin = {78, 2}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {100, -2.66454e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        SimpleDistricHeating.Components.PowerTransfer load annotation(
          Placement(visible = true, transformation(origin = {4, 60}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Continuous.LimPID loadValveControl(controllerType = Modelica.Blocks.Types.SimpleController.P, k = 0.05, yMax = 1, yMin = 0) annotation(
          Placement(visible = true, transformation(origin = {-74, 58}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealInput loadConsumptionRef annotation(
          Placement(visible = true, transformation(origin = {2, 96}, extent = {{-20, -20}, {20, 20}}, rotation = -90), iconTransformation(origin = {4, 94}, extent = {{-20, -20}, {20, 20}}, rotation = -90)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor loadTOut annotation(
          Placement(visible = true, transformation(origin = {42, 40}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.Valve loadValve(Kv = Kv, dp_nom = dp_nom, m_nom = m_nom, theta_min = theta_min, theta_nom = theta_nom) annotation(
          Placement(visible = true, transformation(origin = {-40, 50}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor Ts_sens annotation(
          Placement(visible = true, transformation(origin = {-48, 16}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
        Modelica.Blocks.Interfaces.RealOutput Ts_l annotation(
          Placement(visible = true, transformation(origin = {-50, 32}, extent = {{-6, -6}, {6, 6}}, rotation = 90), iconTransformation(origin = {112, 50}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealOutput Tr_l annotation(
          Placement(visible = true, transformation(origin = {80, 42}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {112, -70}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.Sensors.MassFlowRateSensor mfr_s annotation(
          Placement(visible = true, transformation(origin = {28, 68}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealOutput mfr_l annotation(
          Placement(visible = true, transformation(origin = {54, 70}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {0, -112}, extent = {{-10, -10}, {10, 10}}, rotation = -90)));
        Modelica.Blocks.Sources.Constant load_ref(k = 65) annotation(
          Placement(visible = true, transformation(origin = {-110, 58}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      equation
        connect(loadConsumptionRef, load.powerInput) annotation(
          Line(points = {{2, 96}, {2, 68}}, color = {0, 0, 127}));
        connect(loadTOut.outlet, outlet) annotation(
          Line(points = {{46, 32}, {78, 32}, {78, 2}}, color = {168, 168, 168}));
        connect(loadTOut.T, loadValveControl.u_m) annotation(
          Line(points = {{46, 42}, {64, 42}, {64, -4}, {-74, -4}, {-74, 46}}, color = {0, 0, 127}));
        connect(loadValveControl.y, loadValve.theta) annotation(
          Line(points = {{-62, 58}, {-47, 58}, {-47, 40}}, color = {0, 0, 127}));
        connect(loadValve.outlet, load.inlet) annotation(
          Line(points = {{-40, 60}, {-6, 60}}, color = {168, 168, 168}));
        connect(inlet, Ts_sens.inlet) annotation(
          Line(points = {{-110, 0}, {-40, 0}, {-40, 12}}, color = {168, 168, 168}));
        connect(Ts_sens.outlet, loadValve.inlet) annotation(
          Line(points = {{-40, 20}, {-40, 40}}, color = {168, 168, 168}));
        connect(Ts_sens.T, Ts_l) annotation(
          Line(points = {{-50, 20}, {-50, 32}}, color = {0, 0, 127}));
        connect(Tr_l, loadTOut.T) annotation(
          Line(points = {{80, 42}, {46, 42}}, color = {0, 0, 127}));
        connect(load.outlet, mfr_s.inlet) annotation(
          Line(points = {{14, 60}, {24, 60}}, color = {168, 168, 168}));
        connect(mfr_s.m_flow, mfr_l) annotation(
          Line(points = {{32, 70}, {54, 70}}, color = {0, 0, 127}));
        connect(loadValveControl.u_s, load_ref.y) annotation(
          Line(points = {{-86, 58}, {-99, 58}}, color = {0, 0, 127}));
        connect(mfr_s.outlet, loadTOut.inlet) annotation(
          Line(points = {{32, 60}, {32, 32}, {38, 32}}, color = {168, 168, 168}));
        annotation(
          Icon(graphics = {Rectangle(origin = {0, -10}, extent = {{-60, 50}, {60, -50}}), Polygon(origin = {0, 70}, points = {{-60, -30}, {60, -30}, {0, 30}, {0, 30}, {-60, -30}}), Text(origin = {-1, -5}, extent = {{-55, 21}, {55, -21}}, textString = "%name"), Rectangle(origin = {71, -2}, lineColor = {0, 0, 255}, fillColor = {0, 0, 255}, fillPattern = FillPattern.Solid, extent = {{-11, 6}, {11, -6}}), Rectangle(origin = {-71, 0}, lineColor = {255, 0, 0}, fillColor = {255, 0, 0}, fillPattern = FillPattern.Solid, extent = {{-11, 6}, {11, -6}})}),
          Diagram(coordinateSystem(extent = {{-160, 140}, {140, -20}})));
      end Load;

      model Boiler
        import SI = Modelica.Units.SI;
        parameter Real integralTime = 16 "PI controller integral time constant";
        parameter Real P_max = 10e6 "Maximum power of the boiler";
        parameter Real P_min = 1e3 "Minimum power of the boiler";
        parameter SI.Volume V "Volume inside the Boiler";
        parameter SI.Temperature T_vol "Initial temperature of the volume inside the boiler";
        SimpleDistricHeating.Interfaces.FluidPortInlet inlet annotation(
          Placement(visible = true, transformation(origin = {-98, 60}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-76, 78}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
          Placement(visible = true, transformation(origin = {92, 52}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {76, 70}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        MixingVolume boilerInsideVolume(T_start = T_vol, V = V, allowFlowReversal = false) annotation(
          Placement(visible = true, transformation(origin = {40, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        PowerTransfer boilePowerUnit annotation(
          Placement(visible = true, transformation(origin = {0, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealInput TemperatureReference annotation(
          Placement(visible = true, transformation(origin = {-34, 88}, extent = {{-20, -20}, {20, 20}}, rotation = -90), iconTransformation(origin = {-42, 108}, extent = {{-20, -20}, {20, 20}}, rotation = -90)));
        Modelica.Blocks.Continuous.LimPID boilerPIControl(Nd = 10, Ni = 0.9, Td = 0.1, Ti = 16, controllerType = Modelica.Blocks.Types.SimpleController.PID, k = 50e3, wd = 0, wp = 1, yMax = P_max, yMin = P_min) annotation(
          Placement(visible = true, transformation(origin = {-18, 44}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealInput temperatureFeedback annotation(
          Placement(visible = true, transformation(origin = {-62, 16}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {70, -54}, extent = {{-20, -20}, {20, 20}}, rotation = 180)));
        Modelica.Blocks.Interfaces.RealOutput P_boiler annotation(
          Placement(visible = true, transformation(origin = {32, 44}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {28, 96}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
      equation
        connect(boilerInsideVolume.outlet, outlet) annotation(
          Line(points = {{50, 0}, {92, 0}, {92, 52}}, color = {168, 168, 168}));
        connect(boilePowerUnit.outlet, boilerInsideVolume.inlet) annotation(
          Line(points = {{10, 0}, {30, 0}}, color = {168, 168, 168}));
        connect(boilePowerUnit.inlet, inlet) annotation(
          Line(points = {{-10, 0}, {-98, 0}, {-98, 60}}, color = {168, 168, 168}));
        connect(TemperatureReference, boilerPIControl.u_s) annotation(
          Line(points = {{-34, 88}, {-36, 88}, {-36, 44}, {-30, 44}}, color = {0, 0, 127}));
        connect(boilerPIControl.y, boilePowerUnit.powerInput) annotation(
          Line(points = {{-6, 44}, {-2, 44}, {-2, 8}}, color = {0, 0, 127}));
        connect(temperatureFeedback, boilerPIControl.u_m) annotation(
          Line(points = {{-62, 16}, {-18, 16}, {-18, 32}}, color = {0, 0, 127}));
        connect(P_boiler, boilerPIControl.y) annotation(
          Line(points = {{32, 44}, {-6, 44}}, color = {0, 0, 127}));
        annotation(
          Icon(graphics = {Rectangle(fillColor = {171, 171, 171}, fillPattern = FillPattern.Solid, extent = {{-60, 100}, {60, -100}}), Ellipse(origin = {0, -54}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-40, 40}, {40, -40}}), Polygon(origin = {-1, -51}, lineColor = {255, 0, 0}, fillColor = {255, 0, 0}, fillPattern = FillPattern.Horizontal, points = {{-21, -37}, {-27, -3}, {-21, -13}, {-19, 25}, {-11, 13}, {1, 37}, {13, 13}, {19, 25}, {23, -15}, {27, -5}, {21, -37}, {1, -43}, {-21, -37}}), Polygon(origin = {-1, -51}, lineColor = {255, 0, 0}, fillColor = {255, 255, 0}, fillPattern = FillPattern.Solid, points = {{-15, -37}, {-23, -13}, {-15, -17}, {-15, 3}, {-9, -1}, {1, 25}, {9, -1}, {15, 3}, {17, -17}, {23, -13}, {15, -37}, {1, -43}, {-15, -37}}), Text(origin = {-1, 60}, extent = {{-61, 34}, {61, -34}}, textString = "%name")}));
      end Boiler;

      model CHP
        parameter Real P_init = 25e3 "Initial electrical power production";
        parameter Real eta_electrical = 0.3193 "Average electrical efficiency";
        parameter Real eta_thermal = 0.5453 "Average thermal efficiency";
        parameter Real tau_chp = 26.09 "CHP time constant";
        SimpleDistricHeating.Interfaces.FluidPortInlet inlet annotation(
          Placement(visible = true, transformation(origin = {-104, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-80, -80}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
          Placement(visible = true, transformation(origin = {98, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {82, -80}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealInput electricPRef annotation(
          Placement(visible = true, transformation(origin = {-106, 90}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {-62, 80}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealOutput electricOutput annotation(
          Placement(visible = true, transformation(origin = {98, 90}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {82, 80}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        Modelica.Blocks.Continuous.TransferFunction chpDelay(a = {30, 1}, b = {1}, initType = Modelica.Blocks.Types.Init.InitialOutput, y_start = P_init) annotation(
          Placement(visible = true, transformation(origin = {-64, 90}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Sources.Constant constantElectricEfficience(k = 0.3) annotation(
          Placement(visible = true, transformation(origin = {-56, 56}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Math.Division totalPowerConsumption annotation(
          Placement(visible = true, transformation(origin = {0, 62}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Math.Product product annotation(
          Placement(visible = true, transformation(origin = {22, 36}, extent = {{-10, -10}, {10, 10}}, rotation = -90)));
        Modelica.Blocks.Sources.Constant constantThermalEfficience(k = 0.38) annotation(
          Placement(visible = true, transformation(origin = {64, 60}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.PowerTransfer chpPowerUnit annotation(
          Placement(visible = true, transformation(origin = {24, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      equation
        connect(electricPRef, chpDelay.u) annotation(
          Line(points = {{-106, 90}, {-76, 90}}, color = {0, 0, 127}));
        connect(chpDelay.y, electricOutput) annotation(
          Line(points = {{-52, 90}, {98, 90}}, color = {0, 0, 127}));
        connect(constantElectricEfficience.y, totalPowerConsumption.u2) annotation(
          Line(points = {{-44, 56}, {-12, 56}}, color = {0, 0, 127}));
        connect(chpDelay.y, totalPowerConsumption.u1) annotation(
          Line(points = {{-52, 90}, {-12, 90}, {-12, 68}}, color = {0, 0, 127}));
        connect(totalPowerConsumption.y, product.u2) annotation(
          Line(points = {{11, 62}, {16, 62}, {16, 48}}, color = {0, 0, 127}));
        connect(constantThermalEfficience.y, product.u1) annotation(
          Line(points = {{54, 60}, {28, 60}, {28, 48}}, color = {0, 0, 127}));
        connect(inlet, chpPowerUnit.inlet) annotation(
          Line(points = {{-104, 0}, {14, 0}}, color = {168, 168, 168}));
        connect(chpPowerUnit.outlet, outlet) annotation(
          Line(points = {{34, 0}, {98, 0}}, color = {168, 168, 168}));
        connect(product.y, chpPowerUnit.powerInput) annotation(
          Line(points = {{22, 26}, {22, 8}}, color = {0, 0, 127}));
        annotation(
          Icon(graphics = {Rectangle(origin = {1, 0}, fillColor = {173, 173, 173}, fillPattern = FillPattern.Solid, extent = {{-61, 100}, {61, -100}}), Ellipse(origin = {0, 50}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-40, 40}, {40, -40}}), Polygon(origin = {0, 50}, lineColor = {255, 170, 0}, fillColor = {255, 255, 0}, fillPattern = FillPattern.Solid, lineThickness = 1, points = {{14, 30}, {-4, 30}, {-16, -4}, {-2, 0}, {-14, -30}, {16, 12}, {4, 8}, {4, 8}, {14, 30}}), Ellipse(origin = {0, -50}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-40, 40}, {40, -40}}), Polygon(origin = {-1, -47}, lineColor = {255, 0, 0}, fillColor = {255, 0, 0}, fillPattern = FillPattern.Horizontal, points = {{-21, -37}, {-27, -3}, {-21, -13}, {-19, 25}, {-11, 13}, {1, 37}, {13, 13}, {19, 25}, {23, -15}, {27, -5}, {21, -37}, {1, -43}, {-21, -37}}), Polygon(origin = {-1, -47}, lineColor = {255, 0, 0}, fillColor = {255, 255, 0}, fillPattern = FillPattern.Solid, points = {{-15, -37}, {-23, -13}, {-15, -17}, {-15, 3}, {-9, -1}, {1, 25}, {9, -1}, {15, 3}, {17, -17}, {23, -13}, {15, -37}, {1, -43}, {-15, -37}})}));
      end CHP;

      model ElectricBoiler "Electric boiler with ON/OFF control in a given range"
        import SI = Modelica.Units.SI;
        parameter Real deltaT = 6;
        parameter SI.Volume V "Volume inside the Boiler";
        parameter SI.Temperature T_vol "Initial temperature of the volume inside the boiler";
        SimpleDistricHeating.Interfaces.FluidPortInlet inlet annotation(
          Placement(visible = true, transformation(origin = {-100, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-68, 60}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
          Placement(visible = true, transformation(origin = {100, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {70, 60}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealInput referenceT annotation(
          Placement(visible = true, transformation(origin = {-112, 80}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {-34, 100}, extent = {{-20, -20}, {20, 20}}, rotation = -90)));
        SimpleDistricHeating.Components.MixingVolume eboilerInsideVolume(T_start = T_vol, V = V, allowFlowReversal = false) annotation(
          Placement(visible = true, transformation(origin = {32, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PowerTransfer eboilePowerUnit annotation(
          Placement(visible = true, transformation(origin = {-8, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Logical.OnOffController onOffController(bandwidth = deltaT) annotation(
          Placement(visible = true, transformation(origin = {-60, 74}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Logical.TriggeredTrapezoid triggeredTrapezoid(amplitude = 50e3, rising = 10) annotation(
          Placement(visible = true, transformation(origin = {-24, 74}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      equation
        connect(inlet, eboilePowerUnit.inlet) annotation(
          Line(points = {{-100, 0}, {-18, 0}}, color = {168, 168, 168}));
        connect(eboilePowerUnit.outlet, eboilerInsideVolume.inlet) annotation(
          Line(points = {{2, -1.9984e-16}, {22, -1.9984e-16}}, color = {168, 168, 168}));
        connect(eboilerInsideVolume.outlet, outlet) annotation(
          Line(points = {{42, 0}, {100, 0}}, color = {168, 168, 168}));
        connect(eboilerInsideVolume.temperatureMixVolume, onOffController.u) annotation(
          Line(points = {{38, 6}, {60, 6}, {60, 40}, {-72, 40}, {-72, 68}}, color = {0, 0, 127}));
        connect(referenceT, onOffController.reference) annotation(
          Line(points = {{-112, 80}, {-72, 80}}, color = {0, 0, 127}));
        connect(onOffController.y, triggeredTrapezoid.u) annotation(
          Line(points = {{-49, 74}, {-37, 74}}, color = {255, 0, 255}));
        connect(triggeredTrapezoid.y, eboilePowerUnit.powerInput) annotation(
          Line(points = {{-13, 74}, {-10, 74}, {-10, 8}}, color = {0, 0, 127}));
        annotation(
          Diagram,
          Icon(graphics = {Rectangle(fillColor = {173, 173, 173}, fillPattern = FillPattern.Solid, extent = {{-60, 100}, {60, -100}}), Ellipse(origin = {0, -54}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-40, 40}, {40, -40}}), Polygon(origin = {2, -56}, lineColor = {255, 170, 0}, fillColor = {255, 255, 0}, fillPattern = FillPattern.Solid, lineThickness = 1, points = {{14, 30}, {-4, 30}, {-16, -4}, {-2, 0}, {-14, -30}, {16, 12}, {4, 8}, {4, 8}, {14, 30}}), Text(origin = {1, 29}, extent = {{-55, 27}, {55, -27}}, textString = "%name")}));
      end ElectricBoiler;

      model HeatPump
        SimpleDistricHeating.Interfaces.FluidPortInlet inlet annotation(
          Placement(visible = true, transformation(origin = {-100, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-99, 1}, extent = {{-17, -17}, {17, 17}}, rotation = 0)));
        SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
          Placement(visible = true, transformation(origin = {104, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {100, -1.77636e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        SimpleDistricHeating.Components.PowerTransfer heatPumpPowerUnit annotation(
          Placement(visible = true, transformation(origin = {-24, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealInput powerInputHeatPump annotation(
          Placement(visible = true, transformation(origin = {-98, 64}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {-2, 60}, extent = {{-20, -20}, {20, 20}}, rotation = -90)));
        Modelica.Blocks.Math.Gain heatPumpCOP(k = 4.45) annotation(
          Placement(visible = true, transformation(origin = {-50, 64}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      equation
        connect(inlet, heatPumpPowerUnit.inlet) annotation(
          Line(points = {{-100, 0}, {-34, 0}}, color = {168, 168, 168}));
        connect(heatPumpPowerUnit.outlet, outlet) annotation(
          Line(points = {{-14, 0}, {104, 0}}, color = {168, 168, 168}));
        connect(powerInputHeatPump, heatPumpCOP.u) annotation(
          Line(points = {{-98, 64}, {-62, 64}}, color = {0, 0, 127}));
        connect(heatPumpCOP.y, heatPumpPowerUnit.powerInput) annotation(
          Line(points = {{-39, 64}, {-26, 64}, {-26, 8}}, color = {0, 0, 127}));
        annotation(
          Icon(graphics = {Rectangle(fillColor = {171, 171, 171}, fillPattern = FillPattern.Solid, extent = {{-100, 60}, {100, -60}}), Ellipse(origin = {-38, 0}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-40, 40}, {40, -40}}), Polygon(origin = {-36, 0}, lineColor = {255, 170, 0}, fillColor = {255, 255, 0}, fillPattern = FillPattern.Solid, lineThickness = 1, points = {{14, 30}, {-4, 30}, {-16, -4}, {-2, 0}, {-14, -30}, {16, 12}, {4, 8}, {4, 8}, {14, 30}}), Rectangle(origin = {47, 29}, fillColor = {112, 112, 112}, fillPattern = FillPattern.Solid, extent = {{-33, 3}, {33, -3}}), Rectangle(origin = {47, 13}, fillColor = {112, 112, 112}, fillPattern = FillPattern.Solid, extent = {{-33, 3}, {33, -3}}), Rectangle(origin = {47, -3}, fillColor = {112, 112, 112}, fillPattern = FillPattern.Solid, extent = {{-33, 3}, {33, -3}}), Rectangle(origin = {47, -19}, fillColor = {112, 112, 112}, fillPattern = FillPattern.Solid, extent = {{-33, 3}, {33, -3}}), Rectangle(origin = {47, -33}, fillColor = {112, 112, 112}, fillPattern = FillPattern.Solid, extent = {{-33, 3}, {33, -3}})}));
      end HeatPump;
    end CompositeBlocks;

    model PressureAccumulator
      import SimpleDistricHeating.Media.cp;
      parameter Modelica.Units.SI.Pressure p = 2.5e5 "Fixed pressure";
      parameter Modelica.Units.SI.Temperature T0 = 338.15 "Temperature inside the expansion tank";
      SimpleDistricHeating.Interfaces.FluidPortInlet fluidPort annotation(
        Placement(visible = true, transformation(origin = {0, -82}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-2, -116}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
    equation
      fluidPort.p = p;
      fluidPort.h_out = T0*cp;
      annotation(
        Icon(graphics = {Rectangle(origin = {77, -80}, fillColor = {140, 140, 140}, fillPattern = FillPattern.Solid, extent = {{-3, 20}, {3, -20}}), Rectangle(origin = {-77, -80}, fillColor = {140, 140, 140}, fillPattern = FillPattern.Solid, extent = {{-3, 20}, {3, -20}}), Polygon(origin = {0, -1}, fillColor = {171, 171, 171}, fillPattern = FillPattern.Solid, points = {{-80, 61}, {-60, 81}, {-40, 91}, {-20, 99}, {0, 101}, {20, 99}, {40, 91}, {60, 81}, {80, 61}, {80, -59}, {60, -79}, {40, -89}, {20, -97}, {0, -101}, {-20, -97}, {-40, -89}, {-60, -79}, {-80, -59}, {-80, -59}, {-80, 61}}), Text(origin = {-2, -12}, extent = {{-64, 28}, {64, -28}}, textString = "%name")}));
    end PressureAccumulator;

    model Valve "Linear displacement with constant pressure recovery coefficient"
      import SimpleDistricHeating.Media.rho0;
      import Modelica.Fluid.Utilities.regRoot;
      parameter Modelica.Units.SI.PerUnit theta_nom = 1 "Nominal valve opening";
      parameter Real Kv(unit = "m3/h") = 0 "Metri Flow Coefficient ";
      parameter Modelica.Units.SI.PerUnit theta_min = 0.001 "Minimum opening area, avoid no flow condition, default 3mm diameter";
      constant Modelica.Units.SI.PerUnit pr = 0.85 "Pressure recovery coefficient";
      parameter Modelica.Units.SI.MassFlowRate m_nom = 3 "Peak mass flow rate, for the largest loads";
      parameter Modelica.Units.SI.PressureDifference dp_nom = 4e5 "Pressure drop between supply and return, as imposed by the differential pump";
      Modelica.Units.SI.Area A_v = 2.7778e-5*Kv "Opening area of the valve";
      Modelica.Units.SI.MassFlowRate m_flow "mass flow rate through the valve";
    public
      SimpleDistricHeating.Interfaces.FluidPortInlet inlet(m_flow(min = 0)) annotation(
        Placement(visible = true, transformation(origin = {-100, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-100, -1.77636e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
        Placement(visible = true, transformation(origin = {100, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {100, -1.77636e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      Modelica.Blocks.Interfaces.RealInput theta(min = 0, max = 1) "Valve displacement" annotation(
        Placement(visible = true, transformation(origin = {-96, 72}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {-96, 72}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
    equation
// Mass balance
      inlet.m_flow + outlet.m_flow = 0;
      m_flow = inlet.m_flow;
// Energy balance
      inStream(inlet.h_out) = outlet.h_out;
      inStream(outlet.h_out) = inlet.h_out;
// Momentum balance
      m_flow = homotopy((theta + theta_min)*A_v*sqrt(rho0)*regRoot(inlet.p - outlet.p), (theta + theta_min)/theta_nom*m_nom/dp_nom*(inlet.p - outlet.p));
      annotation(
        Icon(graphics = {Rectangle(origin = {50, 0}, extent = {{-30, 40}, {30, -40}}), Rectangle(origin = {0, -20}, extent = {{-20, 20}, {20, -20}}), Rectangle(origin = {-50, 0}, extent = {{-30, 40}, {30, -40}}), Text(origin = {-3, -69}, extent = {{-71, 31}, {71, -31}}, textString = "%name")}));
    end Valve;

    model PowerTransfer "Monodirectional power input to the flow"
      parameter Modelica.Units.SI.MassFlowRate b = 0.001 "Regularization mass flow rate, avoid null division. Try to keep it low in accordance to the expected mass flow.";
      SimpleDistricHeating.Interfaces.FluidPortInlet inlet(m_flow(min = 0)) annotation(
        Placement(visible = true, transformation(origin = {-98, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-100, -1.11022e-16}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
        Placement(visible = true, transformation(origin = {88, -6}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {100, -1.9984e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      Modelica.Blocks.Interfaces.RealInput powerInput "Power entering the component. " annotation(
        Placement(visible = true, transformation(origin = {-90, 60}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {-20, 80}, extent = {{-20, -20}, {20, 20}}, rotation = -90)));
    equation
// Mass balance
      inlet.m_flow + outlet.m_flow = 0;
// Momentum balance
      inlet.p - outlet.p = 0;
// Energy balance
      inStream(inlet.h_out) + powerInput/max(inlet.m_flow, b) = outlet.h_out;
      inlet.h_out = 0;
//Dummy variable, flow reversal is not allowed
      annotation(
        Icon(graphics = {Polygon(points = {{-100, 0}, {-40, -80}, {40, -80}, {100, 0}, {40, 80}, {-40, 80}, {-40, 80}, {-40, 80}, {-100, 0}}), Text(origin = {-3, 1}, extent = {{-71, 31}, {71, -31}}, textString = "%name")}));
    end PowerTransfer;

    model PumpDifferentialPressure "Imposes a differential pressure that is maintained without losses, at any given mass flow."
      import SimpleDistricHeating.Media.rho0;
      parameter Modelica.Units.SI.Pressure dp "Differential pressure imposed by the pump, pressure increase between inlet and outlet";
      SimpleDistricHeating.Interfaces.FluidPortInlet inlet(m_flow(min = 0)) annotation(
        Placement(visible = true, transformation(origin = {-102, 58}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-100, -40}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
        Placement(visible = true, transformation(origin = {100, -58}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {100, -40}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
    equation
// Mass balance
      inlet.m_flow + outlet.m_flow = 0;
// Energy balance
      inStream(inlet.h_out) + 1/rho0*dp = outlet.h_out;
      inlet.h_out = 0;
// Dummy, not used
// Momentum balance, net pressure increase
      outlet.p - inlet.p = dp;
      annotation(
        Icon(graphics = {Polygon(origin = {0, -80}, fillColor = {171, 171, 171}, fillPattern = FillPattern.Solid, points = {{-40, 20}, {-62, -20}, {60, -20}, {40, 20}, {40, 20}, {-40, 20}}), Polygon(origin = {0, -30}, fillColor = {171, 171, 171}, fillPattern = FillPattern.Solid, points = {{80, 50}, {-80, 50}, {-92, 30}, {-98, 10}, {-100, 0}, {-98, -10}, {-92, -30}, {-80, -50}, {80, -50}, {92, -30}, {98, -10}, {100, 0}, {98, 10}, {92, 30}, {92, 30}, {80, 50}}), Text(origin = {-3, 41}, extent = {{-51, 23}, {51, -23}}, textString = "%name"), Polygon(origin = {10, -32}, fillColor = {0, 0, 255}, fillPattern = FillPattern.Solid, points = {{-60, -30}, {60, 0}, {-60, 30}, {-60, 30}, {-60, -30}})}));
    end PumpDifferentialPressure;

    model MixingVolume "Perfectly mixed volume of water with no accumulation"
      import SI = Modelica.Units.SI;
      import SimpleDistricHeating.Media.cp;
      import SimpleDistricHeating.Media.rho0;
      parameter SI.Volume V = 1 "Volume of water inside the mixing volume";
      parameter SI.Temperature T_start = 298.15 "Starting temperature";
      parameter SI.Temperature T_amb = 288.15 "Ambient temperature";
      parameter SI.ThermalConductance UA = 0 "Thermal conductance of the pipe";
      final parameter SI.Mass M = V*rho0 "Mass of water inside the mixing volume";
      parameter Boolean allowFlowReversal = true "Allow flow reversal through the component";
      SI.MassFlowRate m_flow "Mass flow rate across the volume";
      SI.Temperature Ttilde(start = T_start) "Temperatue of the water inside the volume";
      SI.Temperature T[2] "Temperatue of the water entering/leaving the volume";
      SI.HeatFlowRate Q_amb "Heat losses to ambient";
      SimpleDistricHeating.Interfaces.FluidPortInlet inlet annotation(
        Placement(visible = true, transformation(origin = {-100, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-100, -2.66454e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
        Placement(visible = true, transformation(origin = {92, -10}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {100, -1.77636e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      Modelica.Blocks.Interfaces.RealOutput temperatureMixVolume annotation(
        Placement(visible = true, transformation(origin = {60, 58}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {57, 63}, extent = {{-17, -17}, {17, 17}}, rotation = 0)));
    equation
// Mass balance
      inlet.m_flow + outlet.m_flow = 0;
      m_flow = inlet.m_flow;
// Pressure drop
      inlet.p - outlet.p = 0;
// Energy balance
      M*cp*der(Ttilde) = m_flow*cp*(T[1] - T[2]) - Q_amb;
      Q_amb = UA*(Ttilde - T_amb);
// Boundary equations
      if not allowFlowReversal or m_flow > 0 then
        T[1] = inStream(inlet.h_out)/cp;
        T[2] = Ttilde;
      else
        T[1] = Ttilde;
        T[2] = inStream(outlet.h_out)/cp;
      end if;
      inlet.h_out = T[1]*cp;
      outlet.h_out = T[2]*cp;
      temperatureMixVolume = Ttilde - 273.15;
      annotation(
        Icon(graphics = {Ellipse(extent = {{-80, 80}, {80, -80}})}));
    end MixingVolume;

    model PipePlugFlow "Model of a plug flow pipe with thermal intertia of the metal and ambient losses. Main algorithm based on AixLib's plugflowpipe, developed at EBC, RWTH Aachen University"
      import SI = Modelica.Units.SI;
      import SimpleDistricHeating.Media.cp;
      import SimpleDistricHeating.Media.rho0;
      parameter SI.Temperature T_amb = 298.15 "Ambient temperature";
      parameter SI.Length D = 0.1 "Pipe Diameter";
      parameter SI.Length L "Pipe Length";
      parameter SI.Length h = 0 "Pipe height jump between inlet and outlet, positive upwards";
      parameter Modelica.Units.SI.PerUnit cf = 0.004 "Constant Fanning factor";
      parameter Modelica.Units.SI.Velocity u_nom = 1 "Nominal fluid velocity";
      parameter SI.MassFlowRate m_flow_start = 1 "Starting mass flow";
      parameter SI.MassFlowRate m_flow_small = 0.01 "Minimum mass flow rate for regularization";
      parameter SI.Temperature T_start_in = 298.15 "Temperature input at the start";
      parameter SI.Temperature T_start_out = 298.15 "Temperature output at the start";
      parameter SI.Temperature T_start = 298.15 "Temperature Start";
      parameter SI.Length wallThickness = 0.003 "Thickness of the metal wall";
      parameter SI.Length dIns = 0.05 "Thickness of insulation";
      parameter Modelica.Units.SI.ThermalConductivity kIns = 0.028 "Heat conductivity of pipe insulation";
      parameter Modelica.Units.SI.SpecificHeatCapacity cPip = 500 "Specific heat of pipe wall material. 2300 for PE, 500 for steel";
      parameter Modelica.Units.SI.Density rhoPip = 8000 "Density of pipe wall material. 930 for PE, 8000 for steel";
      parameter Boolean allowFlowReversal = true "Allow flow reversal";
      final parameter SI.HeatCapacity CPip = L*((D + 2*wallThickness)^2 - D^2)*Modelica.Constants.pi/4*cPip*rhoPip "Heat capacity of pipe wall";
      final parameter SI.Volume V_eq = CPip/(rho0*cp) "Equivalent water volume to represent pipe wall thermal inertia";
      final parameter SI.Area A = Modelica.Constants.pi*(D/2)^2;
      parameter SI.MassFlowRate m_flow_nominal = rho0*A*u_nom "Nominal mass flow";
      // Plug flow model to represent mass transportation along a lossless pipe
      BaseClass.PlugFlow plugFlow(D = D, T_start_in = T_start_in, T_start_out = T_start_out, h = h, length = L, m_flow_small = m_flow_small) annotation(
        Placement(visible = true, transformation(origin = {0, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      // Compute the time needed by the water to leave the pipe
      BaseClass.TimeDelayCompute timeDelay(final length = L, final D = D, final m_flow_start = m_flow_start, final m_flow_nominal = m_flow_nominal) annotation(
        Placement(visible = true, transformation(origin = {-4, -36}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      // Heat loss across the pipe length, positive direction
      BaseClass.DirectionalHeatLossPlufFlowPipe outletHeatLoss(final D = D, final dIns = dIns, final kIns = kIns, final cPip = cPip, final rhoPip = rhoPip, final m_flow_nominal = m_flow_nominal, final T_start = T_start, final TAmb = T_amb) annotation(
        Placement(visible = true, transformation(origin = {34, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.BaseClass.DirectionalHeatLossPlufFlowPipe inletHeatLosses(final D = D, final dIns = dIns, final kIns = kIns, final cPip = cPip, final rhoPip = rhoPip, final m_flow_nominal = m_flow_nominal, final T_start = T_start, final TAmb = T_amb) annotation(
        Placement(visible = true, transformation(origin = {-54, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
      // Mixing volume representing a lumped wall thermal inertia
      SimpleDistricHeating.Components.MixingVolume mixingVolume(final V = V_eq, final T_start = T_start, final allowFlowReversal = allowFlowReversal) annotation(
        Placement(visible = true, transformation(origin = {68, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Interfaces.FluidPortInlet fluidPortInlet annotation(
        Placement(visible = true, transformation(origin = {-100, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-100, -1.77636e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      SimpleDistricHeating.Interfaces.FluidPortOutlet fluidPortOutlet annotation(
        Placement(visible = true, transformation(origin = {100, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {100, -1.77636e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.MassFlowRateSensor massFlowRateSensor annotation(
        Placement(visible = true, transformation(origin = {-28, 8}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    equation
      connect(timeDelay.tau, outletHeatLoss.tau) annotation(
        Line(points = {{6, -32}, {16, -32}, {16, 8}, {24, 8}}, color = {0, 0, 127}));
      connect(timeDelay.tau_rev, inletHeatLosses.tau) annotation(
        Line(points = {{6, -40}, {22, -40}, {22, -8}, {-44, -8}}, color = {0, 0, 127}));
      connect(inletHeatLosses.inlet, massFlowRateSensor.inlet) annotation(
        Line(points = {{-44, 0}, {-32, 0}}, color = {168, 168, 168}));
      connect(massFlowRateSensor.outlet, plugFlow.inlet) annotation(
        Line(points = {{-24, 0}, {-10, 0}}, color = {168, 168, 168}));
      connect(fluidPortInlet, inletHeatLosses.outlet) annotation(
        Line(points = {{-100, 0}, {-64, 0}}, color = {168, 168, 168}));
      connect(plugFlow.outlet, outletHeatLoss.inlet) annotation(
        Line(points = {{10, 0}, {24, 0}}, color = {168, 168, 168}));
      connect(outletHeatLoss.outlet, mixingVolume.inlet) annotation(
        Line(points = {{44, 0}, {58, 0}}, color = {168, 168, 168}));
      connect(mixingVolume.outlet, fluidPortOutlet) annotation(
        Line(points = {{78, 0}, {100, 0}}, color = {168, 168, 168}));
      connect(massFlowRateSensor.m_flow, timeDelay.m_flow) annotation(
        Line(points = {{-24, 10}, {-18, 10}, {-18, -32}, {-12, -32}}, color = {0, 0, 127}));
      annotation(
        Icon(graphics = {Rectangle(extent = {{-80, 40}, {80, -40}}), Text(origin = {0, -1}, extent = {{-56, 23}, {56, -23}}, textString = "%name")}));
    end PipePlugFlow;

    model PipeTI
      parameter Modelica.Units.SI.Length L "Length";
      parameter Modelica.Units.SI.Length D "Internal diameter";
      // parameter Modelica.Units.SI.PerUnit epsilon "Relative roughness";
      parameter Modelica.Units.SI.PerUnit cf = 0.004 "Costant Fanning friction coefficient";
      parameter Modelica.Units.SI.Velocity u_nom = 1.5 "Nominal fluid velocity";
      parameter Boolean thermalInertia = true "= true account for metal thermal inertia";
      parameter Modelica.Units.SI.Length dWall = 0.003 "Metal tube thickness";
      parameter Real rhomcm(unit = "J/(m3.K)") = 3.12e6 "Metal heat capacity per unit volume [J/m^3.K]; steel = 3.12e6";
      parameter Modelica.Units.SI.ThermalConductivity lambda = 45 "Thermal conductivity; steel = 45";
      parameter Modelica.Units.SI.Length dIns = 0.2 "Pipe insulation thickness";
      parameter Modelica.Units.SI.ThermalConductivity conductivity_pipe_ins = 0.02 "Pipe insulation thermal conductivity";
      parameter Modelica.Units.SI.ThermalConductance UA = L*(2*conductivity_pipe_ins*Modelica.Constants.pi)/(log((D/2 + dWall + dIns)/(D/2 + dWall))) "Thermal conductance pipe external ambient";
      parameter Modelica.Units.SI.Temperature T_ext = 298.15 "External temperature";
      parameter Modelica.Units.SI.Temperature T_start = 273.15 + 64 "Temperature start value";
      parameter Integer N = 2 "Number of finite volumes";
      parameter Boolean allowFlowReversal = true "= true allows flow reversal" annotation(
        Evaluate = true);
      import Modelica.Constants.pi;
      import Modelica.Fluid.Utilities.regSquare;
      import SimpleDistricHeating.Media.cp;
      final parameter Modelica.Units.SI.Area A = pi*D^2/4;
      final parameter Modelica.Units.SI.Length omega = pi*D;
      final parameter Modelica.Units.SI.Density rho = Media.rho0;
      final parameter Modelica.Units.SI.Volume V = A*L/N "Single section volume";
      final parameter Modelica.Units.SI.PressureDifference dp_nom = cf/2*rho*omega*L/A*u_nom^2 "Nominal pressure drop";
      final parameter Modelica.Units.SI.MassFlowRate m_flow_nom = rho*A*u_nom "Nominal mass flow rate";
      final parameter Modelica.Units.SI.Area Am = ((D/2 + dWall)^2 - (D/2)^2)*pi "Area of the metal tube cross-section";
      final parameter Modelica.Units.SI.HeatCapacity Cm = L*Am*rhomcm "Total heat capacity";
      final parameter Modelica.Units.SI.ThermalConductance U_wm = lambda*2*Modelica.Constants.pi/log((D/2 + D/2 + dWall)/D) "Thermal conductance water-metal per unit meter";
      SimpleDistricHeating.Interfaces.FluidPortInlet inlet(m_flow(min = if allowFlowReversal then -1e9 else 0)) annotation(
        Placement(visible = true, transformation(origin = {-80, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-80, -1.33227e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
        Placement(visible = true, transformation(origin = {80, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {80, -1.33227e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      Modelica.Units.SI.MassFlowRate m_flow;
      Modelica.Units.SI.Velocity u;
      Modelica.Units.SI.Temperature Ttilde[N](each start = T_start, each fixed = true, each stateSelect = StateSelect.prefer) "State variable temperatures";
      Modelica.Units.SI.Temperature Twall[N](each start = T_start, each fixed = true, each stateSelect = StateSelect.prefer) "Pipe wall temperature";
      Modelica.Units.SI.Power Q_int[N] "Heat dissipation out of each volume into the wall";
      Modelica.Units.SI.Temperature T[N + 1] "Volume boundary temperatures";
      Modelica.Units.SI.Power Q_ext[N] "Heat dissipation out of each wall cell to the ambient";
      Modelica.Blocks.Interfaces.RealVectorOutput section_T[N] annotation(
        Placement(visible = true, transformation(origin = {2, 62}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {0, 22}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
    equation
// Mass balance
      inlet.m_flow + outlet.m_flow = 0;
// Momentum balance
      m_flow = rho*A*u;
      inlet.p - outlet.p = homotopy(cf/2*rho*omega*L/A*regSquare(u, u_nom*0.05), dp_nom/m_flow_nom*m_flow);
// Energy balance
      if thermalInertia then
        for i in 1:N loop
          rho*V*cp*der(Ttilde[i]) = m_flow*cp*(T[i] - T[i + 1]) - Q_int[i] "Energy balance water";
          L/N*rhomcm*Am*der(Twall[i]) = Q_int[i] + Q_ext[i] "Energy balance wall";
// Heat conduction through the internal half-thickness water to wall
          Q_int[i] = U_wm*L/N*(Ttilde[i] - Twall[i]);
// Heat conduction through the external half-thickness wall to ambient
//Q_ext[i] = (lambda*(2*Modelica.Constants.pi*L/N)*(T_ext - Twall[i]))/(log((2*(D/2+dWall))/(D/2 + (D/2+dWall))));
          Q_ext[i] = UA/N*(T_ext - Twall[i]);
        end for;
      else
        for i in 1:N loop
          rho*V*cp*der(Ttilde[i]) = m_flow*cp*(T[i] - T[i + 1]) - Q_int[i] "Energy balance water";
          Q_int[i] = 0;
          der(Twall[i]) = 0;
// Heat exchange outwards
          Q_ext[i] = UA/N*(T_ext - Ttilde[i]);
        end for;
      end if;
      if m_flow > 0 or not allowFlowReversal then
        T[1] = inStream(inlet.h_out)/cp;
        T[2:end] = Ttilde;
      else
        T[1:end - 1] = Ttilde;
        T[end] = inStream(outlet.h_out)/cp;
      end if;
// Boundary conditions
      m_flow = inlet.m_flow;
      inlet.h_out = Ttilde[1]*cp;
      outlet.h_out = Ttilde[N]*cp;
      for i in 1:N loop
        section_T[i] = Ttilde[i] - 273.15;
      end for;
      annotation(
        Icon(graphics = {Rectangle(extent = {{-80, 20}, {80, -20}}), Text(origin = {-1, -53}, extent = {{-71, 31}, {71, -31}}, textString = "%name")}));
    end PipeTI;

    model DiameterChangeLosses "Models a sudden area change, for example a two pipe joint. Works for a diameter increase as well as a reduction. Allow flow reversal"
      import SI = Modelica.Units.SI;
      import SimpleDistricHeating.Media.rho0;
      import Modelica.Fluid.Utilities.regSquare;
      parameter SI.Length D_i = 0.1 "Input diameter";
      parameter SI.Length D_o = 0.05 "Output diameter";
      parameter SI.PerUnit beta_restriction = 0.5 "Attrition coefficient for a diameter restriction";
      parameter SI.PerUnit beta_increase = 1 "Attrition coefficient for a diameter increase";
      final parameter SI.Area A_i = Modelica.Constants.pi*(D_i/2)^2 "Input area";
      final parameter SI.Area A_o = Modelica.Constants.pi*(D_o/2)^2 "Output area";
      SimpleDistricHeating.Interfaces.FluidPortInlet inlet annotation(
        Placement(visible = true, transformation(origin = {-98, -4}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-78, -1.77636e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
        Placement(visible = true, transformation(origin = {76, -4}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {88, -2.22045e-16}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      SI.PerUnit beta;
    equation
// Mass balance
      inlet.m_flow + outlet.m_flow = 0;
// Pressure loss/gain
      if inlet.m_flow > 0 then
// Based on flux direction and A_i A_o, the area change is a increase or a decrease
        beta = if A_i > A_o then beta_restriction else beta_increase;
        inlet.p - outlet.p = (beta/A_i^2 + 1/(2*A_o^2) - 1/(2*A_i^2))*inlet.m_flow^2/rho0;
      else
// Based on flux direction and A_i A_o, the area change is a increase or a decrease
        beta = if A_o > A_i then beta_restriction else beta_increase;
        outlet.p - inlet.p = (beta/A_o^2 + 1/(2*A_i^2) - 1/(2*A_o^2))*outlet.m_flow^2/rho0;
      end if;
// Energy balance
      inStream(inlet.h_out) = outlet.h_out;
      inStream(outlet.h_out) = inlet.h_out;
      annotation(
        Icon(graphics = {Line(origin = {-10, -40}, points = {{-50, -20}, {10, -20}, {10, 20}, {50, 20}, {50, 20}}), Line(origin = {-10, 40}, points = {{50, -20}, {10, -20}, {10, 20}, {-50, 20}, {-50, 20}})}));
    end DiameterChangeLosses;

    model STES "1D stratified TES, operated at costant mass and with insulation all around."
      import SI = Modelica.Units.SI;
      import SimpleDistricHeating.Media.cp;
      import SimpleDistricHeating.Media.rho0;
      parameter SI.Length h = 1 "Height of the TES";
      parameter SI.Length D = 1 "Diameter of the TES";
      parameter Integer N = 5 "Number of volumes";
      parameter SI.Conductivity lambda_w = 0.4 "Water conductivity for heat exchange between volumes";
      parameter SI.Temperature T_start = 298.15 "Starting temperature";
      parameter SI.Temperature T_amb = 288.15 "Ambient temperature";
      parameter SI.Conductivity lambda = 0.05 "Conductivity of the TES insulation";
      parameter SI.Length dIns = 0.12 "Insulation thickness";
      final parameter SI.ThermalResistance R_L = log((D/2 + dIns)/(D/2))/(lambda*2*Modelica.Constants.pi*h/N) "Lateral thermal resistance [K/W] computed approximating the TES with a cylinder.";
      final parameter SI.ThermalResistance R_T = dIns/(lambda*Modelica.Constants.pi*(D/2)^2) " Flat Top and bottom thermal resistance [K/W] computed approximating the TES with a cylinder.";
      final parameter SI.Area A = Modelica.Constants.pi*(D/2)^2 "Cross section area of the TES";
      final parameter SI.Volume V = h*A "Volume of water inside the TES";
      final parameter SI.Mass M = V*rho0 "Mass of water inside the mixing volume";
      parameter Boolean allowFlowReversal = true "Allow flow reversal through the component";
      SI.MassFlowRate m_flow "Mass flow rate across the volume";
      SI.Temperature Ttilde[N](each start = T_start) "Temperatue of the water inside the volume";
      SI.Temperature T[N + 1] "Temperatue of the water interfaces between volumes";
      SI.HeatFlowRate Q_amb[N] "Heat losses to ambient";
      SI.HeatFlowRate Q_cond[N] "Heat losses to ambient";
      SimpleDistricHeating.Interfaces.FluidPortInlet inlet annotation(
        Placement(visible = true, transformation(origin = {-100, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {0, 98}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
        Placement(visible = true, transformation(origin = {92, -10}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {0, -100}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      Modelica.Blocks.Interfaces.RealOutput tesHotT annotation(
        Placement(visible = true, transformation(origin = {-94, 50}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-90, 50}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
      Modelica.Blocks.Interfaces.RealOutput tesColdT annotation(
        Placement(visible = true, transformation(origin = {-84, 60}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-90, -50}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
    equation
// Mass balance
      inlet.m_flow + outlet.m_flow = 0;
      m_flow = inlet.m_flow;
// Pressure at the bottom of the tank is increased as Stevino
      inlet.p - outlet.p = rho0*h*Modelica.Constants.g_n;
// Energy balance
      for k in 1:N loop
// Volume energy balance
        M/N*cp*der(Ttilde[k]) = m_flow*cp*(T[k] - T[k + 1]) - Q_amb[k] - Q_cond[k];
        if k == 1 then
// Heat exchange with the ambient from flat top face
          Q_amb[k] = (R_T + R_L/R_T*R_L)*(Ttilde[k] - T_amb);
// Heat exchange with 2nd volume
          Q_cond[k] = lambda_w*A/(h/N)*(Ttilde[k] - Ttilde[k + 1]);
        elseif k == N then
// Heat exchange with ambient
          Q_amb[k] = (R_T + R_L/R_T*R_L)*(Ttilde[k] - T_amb);
// Heat exchange with N-1th volume
          Q_cond[k] = lambda_w*A/(h/N)*(Ttilde[k - 1] - Ttilde[k]);
        else
// Heat exchange with the ambient from lateral faces
          Q_amb[k] = 1/R_L*(Ttilde[k] - T_amb);
// Heat exchange with layer above and below
          Q_cond[k] = lambda_w*A/(h/N)*(Ttilde[k + 1] - 2*Ttilde[k] + Ttilde[k - 1]);
        end if;
      end for;
// Boundary equations
      if not allowFlowReversal or m_flow > 0 then
// Hot layer on top, inlet is at the top
        T[1] = inStream(inlet.h_out)/cp;
        T[2:end] = Ttilde;
      else
// Cold layer at the bottom
        T[1:end - 1] = Ttilde;
        T[end] = inStream(outlet.h_out)/cp;
      end if;
      inlet.h_out = T[1]*cp;
      outlet.h_out = T[end]*cp;
// Output temperature, temperature of the volumes
      tesHotT = Ttilde[1] - 273.15;
      tesColdT = Ttilde[N] - 273.15;
      annotation(
        Icon(graphics = {Polygon(origin = {0, -1}, fillColor = {171, 171, 171}, fillPattern = FillPattern.Solid, points = {{-80, 61}, {-60, 81}, {-40, 91}, {-20, 99}, {0, 101}, {20, 99}, {40, 91}, {60, 81}, {80, 61}, {80, -59}, {60, -79}, {40, -89}, {20, -97}, {0, -101}, {-20, -97}, {-40, -89}, {-60, -79}, {-80, -59}, {-80, -59}, {-80, 61}}), Text(origin = {3, 4}, extent = {{-69, 26}, {69, -26}}, textString = "%name"), Line(origin = {0, 60}, points = {{-80, 0}, {80, 0}, {80, 0}}), Line(origin = {0.354442, 39.8488}, points = {{-80, 0}, {80, 0}, {80, 0}}), Line(origin = {-0.354442, -39.8487}, points = {{-80, 0}, {80, 0}, {80, 0}}), Line(origin = {0, -60}, points = {{-80, 0}, {80, 0}, {80, 0}}), Rectangle(origin = {-77, -80}, fillColor = {140, 140, 140}, fillPattern = FillPattern.Solid, extent = {{-3, 20}, {3, -20}}), Rectangle(origin = {77, -80}, fillColor = {140, 140, 140}, fillPattern = FillPattern.Solid, extent = {{-3, 20}, {3, -20}})}));
    end STES;

    model TES "Perfectly mixed TES, operated at costant mass and with insulation all around."
      import SI = Modelica.Units.SI;
      import SimpleDistricHeating.Media.cp;
      import SimpleDistricHeating.Media.rho0;
      parameter SI.Length h = 1 "Height of the TES";
      parameter SI.Length D = 1 "Diameter of the TES";
      parameter SI.Temperature T_start = 298.15 "Starting temperature";
      parameter SI.Temperature T_amb = 288.15 "Ambient temperature";
      parameter SI.Conductivity lambda = 0.05 "Conductivity of the TES insulation";
      parameter SI.Length dIns = 0.12 "Insulation thickness";
      final parameter SI.ThermalResistance R = log((D/2 + dIns)/(D/2))/(lambda*2*Modelica.Constants.pi*h) + 2*dIns/(lambda*Modelica.Constants.pi*(D/2)^2) "Thermal resistance [K/W] computed approximating the TES with a cylinder. Flat top and b ottom";
      final parameter SI.Volume V = h*Modelica.Constants.pi*(D/2)^2 "Volume of water inside the TES";
      final parameter SI.Mass M = V*rho0 "Mass of water inside the mixing volume";
      parameter Boolean allowFlowReversal = true "Allow flow reversal through the component";
      SI.MassFlowRate m_flow "Mass flow rate across the volume";
      SI.Temperature Ttilde(start = T_start) "Temperatue of the water inside the volume";
      SI.Temperature T[2] "Temperatue of the water entering/leaving the volume";
      SI.HeatFlowRate Q_amb "Heat losses to ambient";
      SimpleDistricHeating.Interfaces.FluidPortInlet inlet annotation(
        Placement(visible = true, transformation(origin = {-100, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {0, -100}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
        Placement(visible = true, transformation(origin = {92, -10}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {0, 100}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
      Modelica.Blocks.Interfaces.RealOutput T_tes annotation(
        Placement(visible = true, transformation(origin = {-76, 4}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-90, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
    equation
// Mass balance
      inlet.m_flow + outlet.m_flow = 0;
      m_flow = inlet.m_flow;
// Pressure at the bottom of the tank is increased as Stevino
      inlet.p - outlet.p = rho0*h*Modelica.Constants.g_n;
// Energy balance
      M*cp*der(Ttilde) = m_flow*cp*(T[1] - T[2]) - Q_amb;
      Q_amb = 1/R*(Ttilde - T_amb);
// Boundary equations
      if not allowFlowReversal or m_flow > 0 then
        T[1] = inStream(inlet.h_out)/cp;
        T[2] = Ttilde;
      else
        T[1] = Ttilde;
        T[2] = inStream(outlet.h_out)/cp;
      end if;
      inlet.h_out = T[1]*cp;
      outlet.h_out = T[2]*cp;
      T_tes = Ttilde - 273.15;
      annotation(
        Icon(graphics = {Line(origin = {0, 60}, points = {{-80, 0}, {80, 0}, {80, 0}}), Line(origin = {0.354442, 39.8488}, points = {{-80, 0}, {80, 0}, {80, 0}}), Line(origin = {0, -60}, points = {{-80, 0}, {80, 0}, {80, 0}}), Rectangle(origin = {77, -80}, fillColor = {140, 140, 140}, fillPattern = FillPattern.Solid, extent = {{-3, 20}, {3, -20}}), Polygon(origin = {0, -1}, fillColor = {171, 171, 171}, fillPattern = FillPattern.Solid, points = {{-80, 61}, {-60, 81}, {-40, 91}, {-20, 99}, {0, 101}, {20, 99}, {40, 91}, {60, 81}, {80, 61}, {80, -59}, {60, -79}, {40, -89}, {20, -97}, {0, -101}, {-20, -97}, {-40, -89}, {-60, -79}, {-80, -59}, {-80, -59}, {-80, 61}}), Text(origin = {3, 4}, extent = {{-69, 26}, {69, -26}}, textString = "%name"), Rectangle(origin = {-77, -80}, fillColor = {140, 140, 140}, fillPattern = FillPattern.Solid, extent = {{-3, 20}, {3, -20}})}));
    end TES;
  end Components;

  package Tests
    extends Modelica.Icons.ExamplesPackage;

    model SourceSink
      extends Modelica.Icons.ExamplesPackage;
      SimpleDistricHeating.Components.PressureAccumulator pressureAccumulator(p = 250000) annotation(
        Placement(visible = true, transformation(origin = {72, 84}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant temperature(k = 273.15 + 80) annotation(
        Placement(visible = true, transformation(origin = {-108, 64}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.PressureAccumulator pressureAccumulator1(p = 250000) annotation(
        Placement(visible = true, transformation(origin = {72, 10}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Step temperatureStep(height = 40, offset = 273.15 + 27, startTime = 10) annotation(
        Placement(visible = true, transformation(origin = {-114, -6}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant constant1(k = 1) annotation(
        Placement(visible = true, transformation(origin = {-108, 98}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Step step(height = 1, offset = 1, startTime = 10) annotation(
        Placement(visible = true, transformation(origin = {-114, 24}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sources.IdealMassFlowSource idealMassFlowSource annotation(
        Placement(visible = true, transformation(origin = {-62, 74}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sources.IdealMassFlowSource idealMassFlowSource1 annotation(
        Placement(visible = true, transformation(origin = {-66, -6}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    equation
      connect(step.y, idealMassFlowSource1.massFlow) annotation(
        Line(points = {{-103, 24}, {-76, 24}, {-76, 2}}, color = {0, 0, 127}));
      connect(temperatureStep.y, idealMassFlowSource1.T) annotation(
        Line(points = {{-103, -6}, {-76, -6}, {-76, -3}}, color = {0, 0, 127}));
      connect(temperature.y, idealMassFlowSource.T) annotation(
        Line(points = {{-97, 64}, {-72, 64}, {-72, 77}}, color = {0, 0, 127}));
      connect(constant1.y, idealMassFlowSource.massFlow) annotation(
        Line(points = {{-97, 98}, {-72, 98}, {-72, 82}}, color = {0, 0, 127}));
      connect(idealMassFlowSource1.outlet, pressureAccumulator1.fluidPort) annotation(
        Line(points = {{-56, -6}, {72, -6}, {72, 2}}, color = {168, 168, 168}));
      connect(idealMassFlowSource.outlet, pressureAccumulator.fluidPort) annotation(
        Line(points = {{-52, 74}, {72, 74}, {72, 76}}, color = {168, 168, 168}));
    end SourceSink;

    model PipeValidation
      extends Modelica.Icons.ExamplesPackage;
      SimpleDistricHeating.Components.PressureAccumulator pressureAccumulator1(p = 300000) annotation(
        Placement(visible = true, transformation(origin = {88, 72}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant constant1(k = 1) annotation(
        Placement(visible = true, transformation(origin = {-108, 96}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Step temperatureRef(height = 20, offset = 273.15 + 30, startTime = 10) annotation(
        Placement(visible = true, transformation(origin = {-118, 50}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Step step(height = 20, offset = 273.15 + 30, startTime = 10) annotation(
        Placement(visible = true, transformation(origin = {-118, -50}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant constant2(k = 1) annotation(
        Placement(visible = true, transformation(origin = {-108, -4}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.PressureAccumulator pressureAccumulator(p = 300000) annotation(
        Placement(visible = true, transformation(origin = {88, -28}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sources.IdealMassFlowSource idealMassFlowSource annotation(
        Placement(visible = true, transformation(origin = {-58, 62}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sources.IdealMassFlowSource idealMassFlowSource1 annotation(
        Placement(visible = true, transformation(origin = {-68, -38}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sensors.TemperatureSensor tin annotation(
        Placement(visible = true, transformation(origin = {-22, 68}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.TemperatureSensor tin1 annotation(
        Placement(visible = true, transformation(origin = {-24, -32}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.TemperatureSensor tout annotation(
        Placement(visible = true, transformation(origin = {44, 68}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.TemperatureSensor tout1 annotation(
        Placement(visible = true, transformation(origin = {46, -32}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.PipeTI pipeNoTI(D = 0.1, L = 20, N = 100, T_ext = 288.15, T_start(displayUnit = "K") = 303, UA = 14.1, thermalInertia = false) annotation(
        Placement(visible = true, transformation(origin = {6, 60}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.PipeTI pipeTI(D = 0.1, L = 20, N = 100, T_ext = 288.15, T_start(displayUnit = "degC") = 303.15, UA = 14.1) annotation(
        Placement(visible = true, transformation(origin = {6, -40}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    equation
      connect(step.y, idealMassFlowSource1.T) annotation(
        Line(points = {{-106, -50}, {-78, -50}, {-78, -36}}, color = {0, 0, 127}));
      connect(constant2.y, idealMassFlowSource1.massFlow) annotation(
        Line(points = {{-96, -4}, {-78, -4}, {-78, -30}}, color = {0, 0, 127}));
      connect(temperatureRef.y, idealMassFlowSource.T) annotation(
        Line(points = {{-106, 50}, {-68, 50}, {-68, 64}}, color = {0, 0, 127}));
      connect(constant1.y, idealMassFlowSource.massFlow) annotation(
        Line(points = {{-96, 96}, {-68, 96}, {-68, 70}}, color = {0, 0, 127}));
      connect(idealMassFlowSource1.outlet, tin1.inlet) annotation(
        Line(points = {{-58, -38}, {-58, -40}, {-28, -40}}, color = {168, 168, 168}));
      connect(tout1.outlet, pressureAccumulator.fluidPort) annotation(
        Line(points = {{50, -40}, {88, -40}, {88, -36}}, color = {168, 168, 168}));
      connect(idealMassFlowSource.outlet, tin.inlet) annotation(
        Line(points = {{-48, 62}, {-26, 62}, {-26, 60}}, color = {168, 168, 168}));
      connect(tout.outlet, pressureAccumulator1.fluidPort) annotation(
        Line(points = {{48, 60}, {88, 60}, {88, 64}}, color = {168, 168, 168}));
      connect(tin.outlet, pipeNoTI.inlet) annotation(
        Line(points = {{-18, 60}, {-2, 60}}, color = {168, 168, 168}));
      connect(pipeNoTI.outlet, tout.inlet) annotation(
        Line(points = {{14, 60}, {40, 60}}, color = {168, 168, 168}));
      connect(tin1.outlet, pipeTI.inlet) annotation(
        Line(points = {{-20, -40}, {-2, -40}}, color = {168, 168, 168}));
      connect(pipeTI.outlet, tout1.inlet) annotation(
        Line(points = {{14, -40}, {42, -40}}, color = {168, 168, 168}));
    protected
      annotation(
        Diagram(graphics = {Line(origin = {2, -6}, points = {{0, 0}})}));
    end PipeValidation;

    model ValveValidation
      extends Modelica.Icons.ExamplesPackage;
      Components.Valve variableValve(Kv = 8) annotation(
        Placement(visible = true, transformation(origin = {8, -26}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Valve valve(Kv = 8) annotation(
        Placement(visible = true, transformation(origin = {8, -94}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Step step(height = 3, offset = 1, startTime = 10) annotation(
        Placement(visible = true, transformation(origin = {-108, 80}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.PressureAccumulator pressureAccumulator1(p = 300000) annotation(
        Placement(visible = true, transformation(origin = {80, -14}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant const1(k = 1) annotation(
        Placement(visible = true, transformation(origin = {-108, 8}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant constant4(k = 0) annotation(
        Placement(visible = true, transformation(origin = {-32, -60}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant constant1(k = 273.15 + 80) annotation(
        Placement(visible = true, transformation(origin = {-108, -92}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant constant3(k = 273.15 + 80) annotation(
        Placement(visible = true, transformation(origin = {-108, -24}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant temperature(k = 273.15 + 80) annotation(
        Placement(visible = true, transformation(origin = {-108, 42}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Step step2(height = -0.5, offset = 1, startTime = 10) annotation(
        Placement(visible = true, transformation(origin = {-28, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Valve constantValve(Kv = 8) annotation(
        Placement(visible = true, transformation(origin = {8, 40}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.PressureAccumulator pressureAccumulator2(p = 300000) annotation(
        Placement(visible = true, transformation(origin = {80, -82}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.PressureAccumulator pressureAccumulator(p = 300000) annotation(
        Placement(visible = true, transformation(origin = {80, 52}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant const(k = 1) annotation(
        Placement(visible = true, transformation(origin = {-28, 66}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant constant2(k = 1) annotation(
        Placement(visible = true, transformation(origin = {-108, -60}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sources.IdealMassFlowSource idealMassFlowSource annotation(
        Placement(visible = true, transformation(origin = {-66, 40}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sources.IdealMassFlowSource idealMassFlowSource1 annotation(
        Placement(visible = true, transformation(origin = {-68, -28}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sources.IdealMassFlowSource idealMassFlowSource2 annotation(
        Placement(visible = true, transformation(origin = {-76, -96}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    equation
      connect(step2.y, variableValve.theta) annotation(
        Line(points = {{-16, 0}, {-2, 0}, {-2, -18}}, color = {0, 0, 127}));
      connect(const.y, constantValve.theta) annotation(
        Line(points = {{-17, 66}, {-3, 66}, {-3, 48}}, color = {0, 0, 127}));
      connect(variableValve.outlet, pressureAccumulator1.fluidPort) annotation(
        Line(points = {{18, -26}, {80, -26}, {80, -22}}));
      connect(valve.outlet, pressureAccumulator2.fluidPort) annotation(
        Line(points = {{18, -94}, {80, -94}, {80, -90}}));
      connect(constant4.y, valve.theta) annotation(
        Line(points = {{-20, -60}, {-2, -60}, {-2, -86}}, color = {0, 0, 127}));
      connect(constantValve.outlet, pressureAccumulator.fluidPort) annotation(
        Line(points = {{18, 40}, {80, 40}, {80, 44}}));
      connect(step.y, idealMassFlowSource.massFlow) annotation(
        Line(points = {{-96, 80}, {-76, 80}, {-76, 48}}, color = {0, 0, 127}));
      connect(temperature.y, idealMassFlowSource.T) annotation(
        Line(points = {{-96, 42}, {-76, 42}}, color = {0, 0, 127}));
      connect(constant1.y, idealMassFlowSource2.T) annotation(
        Line(points = {{-96, -92}, {-92, -92}, {-92, -94}, {-86, -94}}, color = {0, 0, 127}));
      connect(const1.y, idealMassFlowSource1.massFlow) annotation(
        Line(points = {{-96, 8}, {-78, 8}, {-78, -20}}, color = {0, 0, 127}));
      connect(constant2.y, idealMassFlowSource2.massFlow) annotation(
        Line(points = {{-96, -60}, {-86, -60}, {-86, -88}}, color = {0, 0, 127}));
      connect(constant3.y, idealMassFlowSource1.T) annotation(
        Line(points = {{-96, -24}, {-78, -24}, {-78, -26}}, color = {0, 0, 127}));
      connect(idealMassFlowSource.outlet, constantValve.inlet) annotation(
        Line(points = {{-56, 40}, {-2, 40}}, color = {168, 168, 168}));
      connect(idealMassFlowSource1.outlet, variableValve.inlet) annotation(
        Line(points = {{-58, -28}, {-2, -28}, {-2, -26}}, color = {168, 168, 168}));
      connect(idealMassFlowSource2.outlet, valve.inlet) annotation(
        Line(points = {{-66, -96}, {-2, -96}, {-2, -94}}, color = {168, 168, 168}));
    protected
    end ValveValidation;

    model PowerTransferValidation
      extends Modelica.Icons.ExamplesPackage;
      SimpleDistricHeating.Components.PowerTransfer powerTransfer annotation(
        Placement(visible = true, transformation(origin = {-28, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Valve valve(A_max = 0.05*0.05*3.1415, Kv = 1) annotation(
        Placement(visible = true, transformation(origin = {50, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.PressureAccumulator pressureAccumulator annotation(
        Placement(visible = true, transformation(origin = {84, 8}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant const1(k = -5*4185) annotation(
        Placement(visible = true, transformation(origin = {-58, 30}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant const2(k = 1) annotation(
        Placement(visible = true, transformation(origin = {22, 30}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant temperature(k = 300) annotation(
        Placement(visible = true, transformation(origin = {-124, 2}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant constant1(k = 1) annotation(
        Placement(visible = true, transformation(origin = {-124, 36}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sources.IdealMassFlowSource idealMassFlowSource annotation(
        Placement(visible = true, transformation(origin = {-86, -2}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sensors.TemperatureSensor temperatureSensor annotation(
        Placement(visible = true, transformation(origin = {6, 2}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.PressureSensor pressureSensor annotation(
        Placement(visible = true, transformation(origin = {-16, 20}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    equation
      connect(valve.outlet, pressureAccumulator.fluidPort) annotation(
        Line(points = {{60, 0}, {84, 0}}));
      connect(const1.y, powerTransfer.powerInput) annotation(
        Line(points = {{-47, 30}, {-31, 30}, {-31, 8}}, color = {0, 0, 127}));
      connect(const2.y, valve.theta) annotation(
        Line(points = {{33, 30}, {39, 30}, {39, 8}}, color = {0, 0, 127}));
      connect(temperature.y, idealMassFlowSource.T) annotation(
        Line(points = {{-112, 2}, {-96, 2}, {-96, 0}}, color = {0, 0, 127}));
      connect(constant1.y, idealMassFlowSource.massFlow) annotation(
        Line(points = {{-112, 36}, {-96, 36}, {-96, 6}}, color = {0, 0, 127}));
      connect(idealMassFlowSource.outlet, powerTransfer.inlet) annotation(
        Line(points = {{-76, -2}, {-38, -2}, {-38, 0}}, color = {168, 168, 168}));
      connect(powerTransfer.outlet, pressureSensor.inlet) annotation(
        Line(points = {{-18, 0}, {-16, 0}, {-16, 12}}, color = {168, 168, 168}));
      connect(powerTransfer.outlet, temperatureSensor.inlet) annotation(
        Line(points = {{-18, 0}, {2, 0}, {2, -6}}, color = {168, 168, 168}));
      connect(temperatureSensor.outlet, valve.inlet) annotation(
        Line(points = {{10, -6}, {10, 0}, {40, 0}}, color = {168, 168, 168}));
    end PowerTransferValidation;

    model PumpValidation
      extends Modelica.Icons.ExamplesPackage;
      SimpleDistricHeating.Components.PumpDifferentialPressure pumpDifferentialPressure(dp = 399999.9999999999) annotation(
        Placement(visible = true, transformation(origin = {-1, 25}, extent = {{-13, -13}, {13, 13}}, rotation = 0)));
      SimpleDistricHeating.Components.PressureAccumulator pressureAccumulator(p = 799999.9999999999) annotation(
        Placement(visible = true, transformation(origin = {65, 41}, extent = {{-19, -19}, {19, 19}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant temperature(k = 300) annotation(
        Placement(visible = true, transformation(origin = {-102, 34}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant constant1(k = 1) annotation(
        Placement(visible = true, transformation(origin = {-102, 68}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sources.IdealMassFlowSource idealMassFlowSource annotation(
        Placement(visible = true, transformation(origin = {-70, 32}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sensors.PressureSensor pressureSensor annotation(
        Placement(visible = true, transformation(origin = {-14, 58}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sensors.PressureSensor pressureSensor1 annotation(
        Placement(visible = true, transformation(origin = {14, 40}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    equation
      connect(pressureAccumulator.fluidPort, pumpDifferentialPressure.outlet) annotation(
        Line(points = {{65, 25}, {65, 17}, {12, 17}}));
      connect(constant1.y, idealMassFlowSource.massFlow) annotation(
        Line(points = {{-90, 68}, {-90, 40}, {-80, 40}}, color = {0, 0, 127}));
      connect(temperature.y, idealMassFlowSource.T) annotation(
        Line(points = {{-90, 34}, {-80, 34}, {-80, 35}}, color = {0, 0, 127}));
      connect(idealMassFlowSource.outlet, pumpDifferentialPressure.inlet) annotation(
        Line(points = {{-60, 32}, {-14, 32}}, color = {168, 168, 168}));
      connect(pressureSensor1.inlet, pumpDifferentialPressure.outlet) annotation(
        Line(points = {{14, 32}, {12, 32}, {12, 18}}, color = {168, 168, 168}));
      connect(pressureSensor.inlet, pumpDifferentialPressure.inlet) annotation(
        Line(points = {{-14, 50}, {-14, 32}}, color = {168, 168, 168}));
    end PumpValidation;

    model PipePlugFlowValidation
      extends Modelica.Icons.ExamplesPackage;
      Modelica.Blocks.Sources.Constant temperature(k = 273.15 + 80) annotation(
        Placement(visible = true, transformation(origin = {-152, 2}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.PressureAccumulator pressureAccumulator(p = 300000) annotation(
        Placement(visible = true, transformation(origin = {86, 16}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.BaseClass.PlugFlow plugFlow(D = 0.1, T_start_in = 303.15, T_start_out = 303.15, cf = 0.004, length = 100, m_flow_small = 0.01, u_nom = 1) annotation(
        Placement(visible = true, transformation(origin = {8, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant constant1(k = 1) annotation(
        Placement(visible = true, transformation(origin = {-152, 36}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sources.IdealMassFlowSource idealMassFlowSource annotation(
        Placement(visible = true, transformation(origin = {-86, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.TemperatureSensor temperatureSensor annotation(
        Placement(visible = true, transformation(origin = {-46, 8}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sensors.TemperatureSensor temperatureSensor1 annotation(
        Placement(visible = true, transformation(origin = {54, 8}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sensors.PressureSensor pressureSensor annotation(
        Placement(visible = true, transformation(origin = {-6, 30}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    equation
      connect(constant1.y, idealMassFlowSource.massFlow) annotation(
        Line(points = {{-140, 36}, {-96, 36}, {-96, 8}}, color = {0, 0, 127}));
      connect(temperature.y, idealMassFlowSource.T) annotation(
        Line(points = {{-140, 2}, {-96, 2}}, color = {0, 0, 127}));
      connect(idealMassFlowSource.outlet, temperatureSensor.inlet) annotation(
        Line(points = {{-76, 0}, {-50, 0}}, color = {168, 168, 168}));
      connect(temperatureSensor.outlet, plugFlow.inlet) annotation(
        Line(points = {{-42, 0}, {-2, 0}}, color = {168, 168, 168}));
      connect(pressureSensor.inlet, plugFlow.inlet) annotation(
        Line(points = {{-6, 22}, {-2, 22}, {-2, 0}}, color = {168, 168, 168}));
      connect(plugFlow.outlet, temperatureSensor1.inlet) annotation(
        Line(points = {{18, 0}, {50, 0}}, color = {168, 168, 168}));
      connect(temperatureSensor1.outlet, pressureAccumulator.fluidPort) annotation(
        Line(points = {{58, 0}, {86, 0}, {86, 8}}, color = {168, 168, 168}));
    protected
    end PipePlugFlowValidation;

    model PipePlugFlowValidation2
      extends Modelica.Icons.ExamplesPackage;
      Modelica.Blocks.Sources.Constant constant1(k = 1) annotation(
        Placement(visible = true, transformation(origin = {-158, 56}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.PressureAccumulator pressureAccumulator(p = 300000) annotation(
        Placement(visible = true, transformation(origin = {106, 36}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.BaseClass.DirectionalHeatLossPlufFlowPipe directionalHeatLossPlufFlowPipe(D = 0.1, TAmb = 298.15, T_start = 303.15, cPip = 502, dIns = 0.1, kIns = 0.028, m_flow_nominal = 3, rhoPip = 8000000) annotation(
        Placement(visible = true, transformation(origin = {-48, 20}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
      SimpleDistricHeating.Components.BaseClass.DirectionalHeatLossPlufFlowPipe directionalHeatLossPlufFlowPipe1(D = 0.1, TAmb = 298.15, T_start = 303.15, cPip = 502, dIns = 0.1, kIns = 0.028, m_flow_nominal = 3, rhoPip = 8000000) annotation(
        Placement(visible = true, transformation(origin = {42, 20}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.BaseClass.PlugFlow plugFlow(D = 0.1, T_start_in = 303.15, T_start_out = 303.15, length = 100, m_flow_small = 0.01) annotation(
        Placement(visible = true, transformation(origin = {8, 20}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant temperature(k = 273.15 + 80) annotation(
        Placement(visible = true, transformation(origin = {-158, 22}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.BaseClass.TimeDelayCompute timeDelayCompute1(D = 0.1, initDelay = false, length = 100, m_flow_nominal = 3, m_flow_start = 1) annotation(
        Placement(visible = true, transformation(origin = {-26, -18}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sources.IdealMassFlowSource idealMassFlowSource annotation(
        Placement(visible = true, transformation(origin = {-110, 20}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sensors.TemperatureSensor temperatureSensor annotation(
        Placement(visible = true, transformation(origin = {-80, 28}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sensors.TemperatureSensor temperatureSensor1 annotation(
        Placement(visible = true, transformation(origin = {74, 28}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.MassFlowRateSensor massFlowRateSensor annotation(
        Placement(visible = true, transformation(origin = {-20, 28}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    equation
      connect(plugFlow.outlet, directionalHeatLossPlufFlowPipe1.inlet) annotation(
        Line(points = {{18, 20}, {32, 20}}));
      connect(timeDelayCompute1.tau, directionalHeatLossPlufFlowPipe1.tau) annotation(
        Line(points = {{-16, -14}, {24, -14}, {24, 28}, {32, 28}}, color = {0, 0, 127}));
      connect(timeDelayCompute1.tau_rev, directionalHeatLossPlufFlowPipe.tau) annotation(
        Line(points = {{-16, -22}, {-4, -22}, {-4, 12}, {-38, 12}}, color = {0, 0, 127}));
      connect(constant1.y, idealMassFlowSource.massFlow) annotation(
        Line(points = {{-146, 56}, {-120, 56}, {-120, 28}}, color = {0, 0, 127}));
      connect(temperature.y, idealMassFlowSource.T) annotation(
        Line(points = {{-146, 22}, {-120, 22}}, color = {0, 0, 127}));
      connect(idealMassFlowSource.outlet, temperatureSensor.inlet) annotation(
        Line(points = {{-100, 20}, {-84, 20}}, color = {168, 168, 168}));
      connect(temperatureSensor.outlet, directionalHeatLossPlufFlowPipe.outlet) annotation(
        Line(points = {{-76, 20}, {-58, 20}}, color = {168, 168, 168}));
      connect(directionalHeatLossPlufFlowPipe.inlet, massFlowRateSensor.inlet) annotation(
        Line(points = {{-38, 20}, {-24, 20}}, color = {168, 168, 168}));
      connect(massFlowRateSensor.outlet, plugFlow.inlet) annotation(
        Line(points = {{-16, 20}, {-2, 20}}, color = {168, 168, 168}));
      connect(directionalHeatLossPlufFlowPipe1.outlet, temperatureSensor1.inlet) annotation(
        Line(points = {{52, 20}, {70, 20}}, color = {168, 168, 168}));
      connect(temperatureSensor1.outlet, pressureAccumulator.fluidPort) annotation(
        Line(points = {{78, 20}, {106, 20}, {106, 28}}, color = {168, 168, 168}));
      connect(massFlowRateSensor.m_flow, timeDelayCompute1.m_flow) annotation(
        Line(points = {{-16, 30}, {-14, 30}, {-14, 0}, {-48, 0}, {-48, -14}, {-34, -14}}, color = {0, 0, 127}));
    end PipePlugFlowValidation2;

    model MixingVolumeValidation
      extends Modelica.Icons.ExamplesPackage;
      SimpleDistricHeating.Components.MixingVolume mixingVolume(T_amb = 288.15, T_start = 298.15, V = 1, allowFlowReversal = false) annotation(
        Placement(visible = true, transformation(origin = {-1.77636e-15, 0}, extent = {{-14, -14}, {14, 14}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant constant1(k = 1) annotation(
        Placement(visible = true, transformation(origin = {-108, 36}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.PressureAccumulator pressureAccumulator(p = 250000) annotation(
        Placement(visible = true, transformation(origin = {72, 12}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant temperature(k = 273.15 + 80) annotation(
        Placement(visible = true, transformation(origin = {-108, 2}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sources.IdealMassFlowSource idealMassFlowSource annotation(
        Placement(visible = true, transformation(origin = {-66, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sensors.TemperatureSensor temperatureSensor annotation(
        Placement(visible = true, transformation(origin = {-34, 8}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.TemperatureSensor temperatureSensor1 annotation(
        Placement(visible = true, transformation(origin = {40, 8}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    equation
      connect(constant1.y, idealMassFlowSource.massFlow) annotation(
        Line(points = {{-96, 36}, {-76, 36}, {-76, 8}}, color = {0, 0, 127}));
      connect(temperature.y, idealMassFlowSource.T) annotation(
        Line(points = {{-96, 2}, {-76, 2}}, color = {0, 0, 127}));
      connect(idealMassFlowSource.outlet, temperatureSensor.inlet) annotation(
        Line(points = {{-56, 0}, {-38, 0}}, color = {168, 168, 168}));
      connect(temperatureSensor.outlet, mixingVolume.inlet) annotation(
        Line(points = {{-30, 0}, {-14, 0}}, color = {168, 168, 168}));
      connect(mixingVolume.outlet, temperatureSensor1.inlet) annotation(
        Line(points = {{14, 0}, {36, 0}}, color = {168, 168, 168}));
      connect(temperatureSensor1.outlet, pressureAccumulator.fluidPort) annotation(
        Line(points = {{44, 0}, {72, 0}, {72, 4}}, color = {168, 168, 168}));
    end MixingVolumeValidation;

    model PipePlugFlowTI
      extends Modelica.Icons.ExamplesPackage;
      SimpleDistricHeating.Components.PipePlugFlow pipePlugFlow(D = 0.0508, L = 20, T_amb = 288.15, T_start(displayUnit = "degC") = 303.15, T_start_in(displayUnit = "degC") = 303.15, T_start_out(displayUnit = "degC") = 303.15, allowFlowReversal = true, cPip = 500, cf = 0.004, dIns = 0.05, kIns = 0.034, m_flow_small = 0.001, m_flow_start = 1, rhoPip = 8000, u_nom = 1, wallThickness = 0.003) annotation(
        Placement(visible = true, transformation(origin = {0, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.PressureAccumulator pressureAccumulator1(p = 300000) annotation(
        Placement(visible = true, transformation(origin = {88, 12}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant massFlowRef(k = 1) annotation(
        Placement(visible = true, transformation(origin = {-112, 20}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Step temperatureRef(height = 20, offset = 273.15 + 30, startTime = 10) annotation(
        Placement(visible = true, transformation(origin = {-118, -10}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sources.IdealMassFlowSource idealMassFlowSource111 annotation(
        Placement(visible = true, transformation(origin = {-70, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sensors.TemperatureSensor T_sens_in annotation(
        Placement(visible = true, transformation(origin = {-34, 8}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.TemperatureSensor T_sens_out annotation(
        Placement(visible = true, transformation(origin = {40, 8}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    equation
      connect(massFlowRef.y, idealMassFlowSource111.massFlow) annotation(
        Line(points = {{-100, 20}, {-80, 20}, {-80, 8}}, color = {0, 0, 127}));
      connect(temperatureRef.y, idealMassFlowSource111.T) annotation(
        Line(points = {{-106, -10}, {-80, -10}, {-80, 3}}, color = {0, 0, 127}));
      connect(idealMassFlowSource111.outlet, T_sens_in.inlet) annotation(
        Line(points = {{-60, 0}, {-38, 0}}, color = {168, 168, 168}));
      connect(T_sens_in.outlet, pipePlugFlow.fluidPortInlet) annotation(
        Line(points = {{-30, 0}, {-10, 0}}, color = {168, 168, 168}));
      connect(pipePlugFlow.fluidPortOutlet, T_sens_out.inlet) annotation(
        Line(points = {{10, 0}, {36, 0}}, color = {168, 168, 168}));
      connect(T_sens_out.outlet, pressureAccumulator1.fluidPort) annotation(
        Line(points = {{44, 0}, {88, 0}, {88, 4}}, color = {168, 168, 168}));
    protected
    end PipePlugFlowTI;

    model SuddenAreaChange
      extends Modelica.Icons.ExamplesPackage;
      Modelica.Blocks.Sources.Step temperatureRef(height = 4, offset = 1, startTime = 10) annotation(
        Placement(visible = true, transformation(origin = {-116, 122}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant constant1(k = 300) annotation(
        Placement(visible = true, transformation(origin = {-116, 86}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.DiameterChangeLosses sectionDecreaseDirect(D_i = 0.1, D_o = 0.05, beta_increase = 1, beta_restriction = 0.5) annotation(
        Placement(visible = true, transformation(origin = {-30, 84}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.PressureAccumulator pressureAccumulator(p = 200000) annotation(
        Placement(visible = true, transformation(origin = {56, 92}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.DiameterChangeLosses sectionDecreaseReverse(D_i = 0.05, D_o = 0.1) annotation(
        Placement(visible = true, transformation(origin = {-30, 20}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
      SimpleDistricHeating.Components.PressureAccumulator pressureAccumulator1(p = 200000) annotation(
        Placement(visible = true, transformation(origin = {56, 28}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Step step(height = 4, offset = 1, startTime = 10) annotation(
        Placement(visible = true, transformation(origin = {-116, 58}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant constant2(k = 300) annotation(
        Placement(visible = true, transformation(origin = {-116, 22}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.DiameterChangeLosses sectionIncreaseDirect(D_i = 0.05, D_o = 0.1, beta_increase = 1, beta_restriction = 0.5) annotation(
        Placement(visible = true, transformation(origin = {-30, -54}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.PressureAccumulator pressureAccumulator2(p = 200000) annotation(
        Placement(visible = true, transformation(origin = {56, -46}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.PressureAccumulator pressureAccumulator3(p = 200000) annotation(
        Placement(visible = true, transformation(origin = {56, -110}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Step step1(height = 4, offset = 1, startTime = 10) annotation(
        Placement(visible = true, transformation(origin = {-116, -16}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Step step2(height = 4, offset = 1, startTime = 10) annotation(
        Placement(visible = true, transformation(origin = {-116, -80}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.DiameterChangeLosses sectionIncreaseReverse(D_i = 0.1, D_o = 0.05) annotation(
        Placement(visible = true, transformation(origin = {-30, -118}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
      Modelica.Blocks.Sources.Constant constant3(k = 300) annotation(
        Placement(visible = true, transformation(origin = {-116, -116}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant constant4(k = 300) annotation(
        Placement(visible = true, transformation(origin = {-116, -52}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sources.IdealMassFlowSource idealMassFlowSource annotation(
        Placement(visible = true, transformation(origin = {-68, 82}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sources.IdealMassFlowSource idealMassFlowSource1 annotation(
        Placement(visible = true, transformation(origin = {-72, 20}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sources.IdealMassFlowSource idealMassFlowSource11 annotation(
        Placement(visible = true, transformation(origin = {-72, -56}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sources.IdealMassFlowSource idealMassFlowSource111 annotation(
        Placement(visible = true, transformation(origin = {-72, -118}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    equation
      connect(sectionDecreaseDirect.outlet, pressureAccumulator.fluidPort) annotation(
        Line(points = {{-20, 84}, {56, 84}}, color = {168, 168, 168}));
      connect(sectionDecreaseReverse.inlet, pressureAccumulator1.fluidPort) annotation(
        Line(points = {{-20, 20}, {56, 20}}, color = {168, 168, 168}));
      connect(sectionIncreaseDirect.outlet, pressureAccumulator2.fluidPort) annotation(
        Line(points = {{-20, -54}, {56, -54}}, color = {168, 168, 168}));
      connect(sectionIncreaseReverse.inlet, pressureAccumulator3.fluidPort) annotation(
        Line(points = {{-20, -118}, {56, -118}}, color = {168, 168, 168}));
      connect(constant1.y, idealMassFlowSource.T) annotation(
        Line(points = {{-104, 86}, {-92, 86}, {-92, 84}, {-78, 84}}, color = {0, 0, 127}));
      connect(temperatureRef.y, idealMassFlowSource.massFlow) annotation(
        Line(points = {{-104, 122}, {-78, 122}, {-78, 90}}, color = {0, 0, 127}));
      connect(idealMassFlowSource.outlet, sectionDecreaseDirect.inlet) annotation(
        Line(points = {{-58, 82}, {-38, 82}, {-38, 84}}, color = {168, 168, 168}));
      connect(idealMassFlowSource1.outlet, sectionDecreaseReverse.outlet) annotation(
        Line(points = {{-62, 20}, {-38, 20}}, color = {168, 168, 168}));
      connect(constant2.y, idealMassFlowSource1.T) annotation(
        Line(points = {{-104, 22}, {-82, 22}}, color = {0, 0, 127}));
      connect(step.y, idealMassFlowSource1.massFlow) annotation(
        Line(points = {{-104, 58}, {-82, 58}, {-82, 28}}, color = {0, 0, 127}));
      connect(step1.y, idealMassFlowSource11.massFlow) annotation(
        Line(points = {{-104, -16}, {-82, -16}, {-82, -48}}, color = {0, 0, 127}));
      connect(constant4.y, idealMassFlowSource11.T) annotation(
        Line(points = {{-104, -52}, {-82, -52}, {-82, -54}}, color = {0, 0, 127}));
      connect(idealMassFlowSource11.outlet, sectionIncreaseDirect.inlet) annotation(
        Line(points = {{-62, -56}, {-38, -56}, {-38, -54}}, color = {168, 168, 168}));
      connect(step2.y, idealMassFlowSource111.massFlow) annotation(
        Line(points = {{-104, -80}, {-82, -80}, {-82, -110}}, color = {0, 0, 127}));
      connect(constant3.y, idealMassFlowSource111.T) annotation(
        Line(points = {{-104, -116}, {-82, -116}}, color = {0, 0, 127}));
      connect(idealMassFlowSource111.outlet, sectionIncreaseReverse.outlet) annotation(
        Line(points = {{-62, -118}, {-38, -118}}, color = {168, 168, 168}));
    end SuddenAreaChange;

    model OneLayerTESValidation
      extends Modelica.Icons.ExamplesPackage;
      Modelica.Blocks.Sources.Constant constant1(k = 10) annotation(
        Placement(visible = true, transformation(origin = {-108, 92}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.PressureAccumulator pressureAccumulator(p = 150000) annotation(
        Placement(visible = true, transformation(origin = {78, 112}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant temperature(k = 273.15 + 65) annotation(
        Placement(visible = true, transformation(origin = {-108, 58}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.PressureAccumulator pressureAccumulator1(p = 150000) annotation(
        Placement(visible = true, transformation(origin = {-50, -96}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
      Modelica.Blocks.Sources.Constant constant2(k = 273.15 + 80) annotation(
        Placement(visible = true, transformation(origin = {106, -20}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
      Modelica.Blocks.Sources.Constant constant3(k = 10) annotation(
        Placement(visible = true, transformation(origin = {106, -52}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
      Components.Sources.IdealMassFlowSource idealMassFlowSource annotation(
        Placement(visible = true, transformation(origin = {-66, 56}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sources.IdealMassFlowSource idealMassFlowSource1 annotation(
        Placement(visible = true, transformation(origin = {70, -28}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
      Components.Sensors.TemperatureSensor coldInT annotation(
        Placement(visible = true, transformation(origin = {-18, 64}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.TemperatureSensor coldInT1 annotation(
        Placement(visible = true, transformation(origin = {-20, -58}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.TemperatureSensor hotInT annotation(
        Placement(visible = true, transformation(origin = {24, 112}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.TemperatureSensor hotInT1 annotation(
        Placement(visible = true, transformation(origin = {30, -14}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.PressureSensor pressureSensor annotation(
        Placement(visible = true, transformation(origin = {0, 120}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sensors.PressureSensor coldPsens annotation(
        Placement(visible = true, transformation(origin = {26, 78}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.PressureSensor coldPsens1 annotation(
        Placement(visible = true, transformation(origin = {18, -48}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.PressureSensor hotPsens1 annotation(
        Placement(visible = true, transformation(origin = {0, 4}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.TES dischargingTes(D = 1.7, T_start = 353.15, h = 5) annotation(
        Placement(visible = true, transformation(origin = {0, 84}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.TES chargingTes(D = 1.7, T_start = 338.15, h = 5) annotation(
        Placement(visible = true, transformation(origin = {0, -32}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    equation
      connect(temperature.y, idealMassFlowSource.T) annotation(
        Line(points = {{-96, 58}, {-76, 58}}, color = {0, 0, 127}));
      connect(constant1.y, idealMassFlowSource.massFlow) annotation(
        Line(points = {{-96, 92}, {-76, 92}, {-76, 64}}, color = {0, 0, 127}));
      connect(constant2.y, idealMassFlowSource1.T) annotation(
        Line(points = {{96, -20}, {80, -20}, {80, -30}}, color = {0, 0, 127}));
      connect(constant3.y, idealMassFlowSource1.massFlow) annotation(
        Line(points = {{96, -52}, {80, -52}, {80, -36}}, color = {0, 0, 127}));
      connect(idealMassFlowSource.outlet, coldInT.inlet) annotation(
        Line(points = {{-56, 56}, {-22, 56}}, color = {168, 168, 168}));
      connect(idealMassFlowSource1.outlet, hotInT1.outlet) annotation(
        Line(points = {{60, -28}, {34, -28}, {34, -22}}, color = {168, 168, 168}));
      connect(coldInT1.inlet, pressureAccumulator1.fluidPort) annotation(
        Line(points = {{-24, -66}, {-50, -66}, {-50, -88}}, color = {168, 168, 168}));
      connect(hotInT.outlet, pressureAccumulator.fluidPort) annotation(
        Line(points = {{28, 104}, {78, 104}}, color = {168, 168, 168}));
      connect(coldInT1.outlet, chargingTes.inlet) annotation(
        Line(points = {{-16, -66}, {0, -66}, {0, -42}}, color = {168, 168, 168}));
      connect(chargingTes.outlet, hotInT1.inlet) annotation(
        Line(points = {{0, -22}, {26, -22}}, color = {168, 168, 168}));
      connect(coldPsens1.inlet, chargingTes.inlet) annotation(
        Line(points = {{18, -56}, {0, -56}, {0, -42}}, color = {168, 168, 168}));
      connect(hotPsens1.inlet, chargingTes.outlet) annotation(
        Line(points = {{0, -4}, {0, -22}}, color = {168, 168, 168}));
      connect(coldInT.outlet, dischargingTes.inlet) annotation(
        Line(points = {{-14, 56}, {0, 56}, {0, 74}}, color = {168, 168, 168}));
      connect(dischargingTes.outlet, hotInT.inlet) annotation(
        Line(points = {{0, 94}, {0, 104}, {20, 104}}, color = {168, 168, 168}));
      connect(pressureSensor.inlet, dischargingTes.outlet) annotation(
        Line(points = {{0, 112}, {0, 94}}, color = {168, 168, 168}));
      connect(coldPsens.inlet, dischargingTes.inlet) annotation(
        Line(points = {{26, 70}, {0, 70}, {0, 74}}));
    end OneLayerTESValidation;

    model StratifiedTESValidation
      extends Modelica.Icons.ExamplesPackage;
      Modelica.Blocks.Sources.Constant constant1(k = 10) annotation(
        Placement(visible = true, transformation(origin = {-108, 92}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.PressureAccumulator pressureAccumulator(p = 150000) annotation(
        Placement(visible = true, transformation(origin = {78, 112}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant temperature(k = 273.15 + 65) annotation(
        Placement(visible = true, transformation(origin = {-108, 58}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.PressureAccumulator pressureAccumulator1(p = 150000) annotation(
        Placement(visible = true, transformation(origin = {-60, -60}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
      Modelica.Blocks.Sources.Constant constant2(k = 273.15 + 80) annotation(
        Placement(visible = true, transformation(origin = {106, -2}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
      Modelica.Blocks.Sources.Constant constant3(k = 0) annotation(
        Placement(visible = true, transformation(origin = {106, -34}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
      Components.Sources.IdealMassFlowSource idealMassFlowSource annotation(
        Placement(visible = true, transformation(origin = {-66, 56}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sources.IdealMassFlowSource idealMassFlowSource1 annotation(
        Placement(visible = true, transformation(origin = {70, -10}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
      Components.Sensors.TemperatureSensor coldT annotation(
        Placement(visible = true, transformation(origin = {-18, 64}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.TemperatureSensor coldT1 annotation(
        Placement(visible = true, transformation(origin = {-20, -40}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.TemperatureSensor hotT annotation(
        Placement(visible = true, transformation(origin = {24, 112}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.TemperatureSensor hotT1 annotation(
        Placement(visible = true, transformation(origin = {30, 4}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.PressureSensor hotP annotation(
        Placement(visible = true, transformation(origin = {0, 120}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.Sensors.PressureSensor coldP annotation(
        Placement(visible = true, transformation(origin = {26, 78}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.PressureSensor coldP1 annotation(
        Placement(visible = true, transformation(origin = {18, -30}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.Sensors.PressureSensor hotP1 annotation(
        Placement(visible = true, transformation(origin = {0, 22}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.STES dischargingTES(D = 1.7, N = 10, T_start = 353.15, h = 5) annotation(
        Placement(visible = true, transformation(origin = {0, 82}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.STES chargingTES(D = 1.7, N = 10, T_amb = 288.15, T_start = 338.15, h = 5) annotation(
        Placement(visible = true, transformation(origin = {0, -22}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    equation
      connect(temperature.y, idealMassFlowSource.T) annotation(
        Line(points = {{-96, 58}, {-76, 58}}, color = {0, 0, 127}));
      connect(constant1.y, idealMassFlowSource.massFlow) annotation(
        Line(points = {{-96, 92}, {-76, 92}, {-76, 64}}, color = {0, 0, 127}));
      connect(constant2.y, idealMassFlowSource1.T) annotation(
        Line(points = {{95, -2}, {79, -2}, {79, -12}}, color = {0, 0, 127}));
      connect(constant3.y, idealMassFlowSource1.massFlow) annotation(
        Line(points = {{95, -34}, {79, -34}, {79, -18}}, color = {0, 0, 127}));
      connect(idealMassFlowSource.outlet, coldT.inlet) annotation(
        Line(points = {{-56, 56}, {-22, 56}}, color = {168, 168, 168}));
      connect(idealMassFlowSource1.outlet, hotT1.outlet) annotation(
        Line(points = {{60, -10}, {34, -10}, {34, -4}}, color = {168, 168, 168}));
      connect(coldT1.inlet, pressureAccumulator1.fluidPort) annotation(
        Line(points = {{-24, -48}, {-60, -48}, {-60, -52}}, color = {168, 168, 168}));
      connect(hotT.outlet, pressureAccumulator.fluidPort) annotation(
        Line(points = {{28, 104}, {78, 104}}, color = {168, 168, 168}));
      connect(coldT.outlet, dischargingTES.outlet) annotation(
        Line(points = {{-14, 56}, {0, 56}, {0, 72}}, color = {168, 168, 168}));
      connect(dischargingTES.inlet, hotP.inlet) annotation(
        Line(points = {{0, 92}, {0, 112}}, color = {168, 168, 168}));
      connect(dischargingTES.inlet, hotT.inlet) annotation(
        Line(points = {{0, 92}, {4, 92}, {4, 104}, {20, 104}}, color = {168, 168, 168}));
      connect(coldP.inlet, dischargingTES.outlet) annotation(
        Line(points = {{26, 70}, {0, 70}, {0, 72}}, color = {168, 168, 168}));
      connect(hotT1.inlet, chargingTES.inlet) annotation(
        Line(points = {{26, -4}, {0, -4}, {0, -12}}, color = {168, 168, 168}));
      connect(hotP1.inlet, chargingTES.inlet) annotation(
        Line(points = {{0, 14}, {0, -12}}, color = {168, 168, 168}));
      connect(coldT1.outlet, chargingTES.outlet) annotation(
        Line(points = {{-16, -48}, {0, -48}, {0, -32}}, color = {168, 168, 168}));
      connect(coldP1.inlet, chargingTES.outlet) annotation(
        Line(points = {{18, -38}, {0, -38}, {0, -32}}, color = {168, 168, 168}));
    end StratifiedTESValidation;

    model EboilerTest
      extends Modelica.Icons.ExamplesPackage;
      SimpleDistricHeating.Components.Sources.IdealMassFlowSource idealMassFlowSource annotation(
        Placement(visible = true, transformation(origin = {-64, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant constant1(k = 1) annotation(
        Placement(visible = true, transformation(origin = {-106, 36}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant temperature(k = 273.15 + 74) annotation(
        Placement(visible = true, transformation(origin = {-106, 2}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      SimpleDistricHeating.Components.CompositeBlocks.ElectricBoiler electricBoiler(T_vol = 338.15, V = 0.5, deltaT = 6) annotation(
        Placement(visible = true, transformation(origin = {-4, -6}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Components.PressureAccumulator pressureAccumulator annotation(
        Placement(visible = true, transformation(origin = {62, 8}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      Modelica.Blocks.Sources.Constant const(k = 80) annotation(
        Placement(visible = true, transformation(origin = {-36, 32}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    equation
      connect(temperature.y, idealMassFlowSource.T) annotation(
        Line(points = {{-95, 2}, {-75, 2}}, color = {0, 0, 127}));
      connect(constant1.y, idealMassFlowSource.massFlow) annotation(
        Line(points = {{-95, 36}, {-75, 36}, {-75, 8}}, color = {0, 0, 127}));
      connect(idealMassFlowSource.outlet, electricBoiler.inlet) annotation(
        Line(points = {{-54, 0}, {-10, 0}}, color = {168, 168, 168}));
      connect(electricBoiler.outlet, pressureAccumulator.fluidPort) annotation(
        Line(points = {{4, 0}, {62, 0}}, color = {168, 168, 168}));
      connect(const.y, electricBoiler.referenceT) annotation(
        Line(points = {{-24, 32}, {-8, 32}, {-8, 4}}, color = {0, 0, 127}));
    end EboilerTest;
  end Tests;

  package Examples
    extends Modelica.Icons.ExamplesPackage;

    package NetworkExamples
      extends Modelica.Icons.ExamplesPackage;

      model SingleLoadNetworkPlugFlow
        extends Modelica.Icons.ExamplesPackage;
        SimpleDistricHeating.Components.PumpDifferentialPressure pump(dp = 399999.9999999999) annotation(
          Placement(visible = true, transformation(origin = {-24, 44}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PowerTransfer boiler annotation(
          Placement(visible = true, transformation(origin = {-70, 40}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Continuous.LimPID boilerControl(Ti = 1, controllerType = Modelica.Blocks.Types.SimpleController.PI, k = 5e3, yMax = 500e3, yMin = 0) annotation(
          Placement(visible = true, transformation(origin = {-84, 88}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Sources.Constant boilerRef(k = 80) annotation(
          Placement(visible = true, transformation(origin = {-122, 88}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Sources.Constant loadValveRef(k = 65) annotation(
          Placement(visible = true, transformation(origin = {26, 88}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Sources.Exponentials load0to10(fallTimeConst = 240, offset = -50e3, outMax = -150e3, riseTime = 1104, riseTimeConst = 240, startTime = 1800) annotation(
          Placement(visible = true, transformation(origin = {54, 124}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PressureAccumulator expansionTank(p = 300000) annotation(
          Placement(visible = true, transformation(origin = {-116, 40}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor boilerOt annotation(
          Placement(visible = true, transformation(origin = {-46, 48}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor s0In annotation(
          Placement(visible = true, transformation(origin = {4, 48}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor s0Out annotation(
          Placement(visible = true, transformation(origin = {52, 48}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor r0In annotation(
          Placement(visible = true, transformation(origin = {88, 56}, extent = {{-10, -10}, {10, 10}}, rotation = -90)));
        Components.CompositeBlocks.Load load annotation(
          Placement(visible = true, transformation(origin = {70, 82}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor r0Out annotation(
          Placement(visible = true, transformation(origin = {58, -8}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        Components.PipePlugFlow pipe_s(D = 0.0508, L = 20, T_amb = 298.15, T_start = 343.15, T_start_in = 343.15, T_start_out = 343.15, kIns = 0.04) annotation(
          Placement(visible = true, transformation(origin = {26, 40}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipePlugFlow pipe_r(D = 0.0508, L = 20, T_amb = 298.15, T_start = 337.15, T_start_in = 337.15, T_start_out = 337.15, kIns = 0.04) annotation(
          Placement(visible = true, transformation(origin = {80, 24}, extent = {{-10, -10}, {10, 10}}, rotation = -90)));
      equation
        connect(boilerControl.y, boiler.powerInput) annotation(
          Line(points = {{-73, 88}, {-73, 48}}, color = {0, 0, 127}));
        connect(boilerRef.y, boilerControl.u_s) annotation(
          Line(points = {{-111, 88}, {-97, 88}}, color = {0, 0, 127}));
        connect(expansionTank.fluidPort, boiler.inlet) annotation(
          Line(points = {{-104, 40}, {-79.8, 40}}));
        connect(boiler.outlet, boilerOt.inlet) annotation(
          Line(points = {{-60, 40}, {-50, 40}}, color = {168, 168, 168}));
        connect(boilerOt.outlet, pump.inlet) annotation(
          Line(points = {{-42, 40}, {-36, 40}, {-36, 41}, {-34, 41}}, color = {168, 168, 168}));
        connect(pump.outlet, s0In.inlet) annotation(
          Line(points = {{-14, 41}, {-5, 41}, {-5, 40}, {0, 40}}, color = {168, 168, 168}));
        connect(boilerOt.T, boilerControl.u_m) annotation(
          Line(points = {{-42, 50}, {-40, 50}, {-40, 76}, {-84, 76}}, color = {0, 0, 127}));
        connect(s0Out.outlet, load.inlet) annotation(
          Line(points = {{56, 40}, {60, 40}, {60, 82}}, color = {168, 168, 168}));
        connect(load.outlet, r0In.inlet) annotation(
          Line(points = {{80, 82}, {80, 60}}, color = {168, 168, 168}));
        connect(r0Out.outlet, boiler.inlet) annotation(
          Line(points = {{54, 0}, {-80, 0}, {-80, 40}}, color = {168, 168, 168}));
        connect(s0In.outlet, pipe_s.fluidPortInlet) annotation(
          Line(points = {{8, 40}, {16, 40}}, color = {168, 168, 168}));
        connect(pipe_s.fluidPortOutlet, s0Out.inlet) annotation(
          Line(points = {{36, 40}, {48, 40}}, color = {168, 168, 168}));
        connect(loadValveRef.y, load.valveRef) annotation(
          Line(points = {{38, 88}, {56, 88}}, color = {0, 0, 127}));
        connect(load0to10.y, load.loadConsumptionRef) annotation(
          Line(points = {{66, 124}, {70, 124}, {70, 92}}, color = {0, 0, 127}));
        connect(r0In.outlet, pipe_r.fluidPortInlet) annotation(
          Line(points = {{80, 52}, {80, 34}}, color = {168, 168, 168}));
        connect(pipe_r.fluidPortOutlet, r0Out.inlet) annotation(
          Line(points = {{80, 14}, {80, 0}, {62, 0}}, color = {168, 168, 168}));
      protected
        annotation(
          Diagram);
      end SingleLoadNetworkPlugFlow;

      model SingleLoadNetworkLoadBlock
        extends Modelica.Icons.ExamplesPackage;
        SimpleDistricHeating.Components.PumpDifferentialPressure pump(dp = 399999.9999999999) annotation(
          Placement(visible = true, transformation(origin = {-4, 4}, extent = {{-14, -14}, {14, 14}}, rotation = 0)));
        SimpleDistricHeating.Components.PowerTransfer boiler annotation(
          Placement(visible = true, transformation(origin = {-60, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Continuous.LimPID boilerControl(Ti = 1, controllerType = Modelica.Blocks.Types.SimpleController.PI, k = 5e3, yMax = 500e3, yMin = 0) annotation(
          Placement(visible = true, transformation(origin = {-74, 58}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Sources.Constant boilerRef(k = 80) annotation(
          Placement(visible = true, transformation(origin = {-112, 58}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Sources.Constant loadValveRef(k = 65) annotation(
          Placement(visible = true, transformation(origin = {34, 40}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Sources.Exponentials load0to10(fallTimeConst = 240, offset = -50e3, outMax = -150e3, riseTime = 1104, riseTimeConst = 240, startTime = 1800) annotation(
          Placement(visible = true, transformation(origin = {54, 68}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PressureAccumulator expansionTank(p = 300000) annotation(
          Placement(visible = true, transformation(origin = {-92, 12}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI s0(D = 0.0508, L = 20, N = 20, T_ext = 288.15, T_start(displayUnit = "K") = 343.15, UA = 14.1, cf = 0.004, dWall = 0.003, lambda = 45, rhomcm = 3.12e6, u_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {46, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI r0(D = 0.0508, L = 20, N = 20, T_ext = 288.15, T_start(displayUnit = "degC") = 337.65, UA = 14.1, cf = 0.004, dWall = 0.003, lambda = 45, rhomcm = 3.12e6, u_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {100, -12}, extent = {{-10, -10}, {10, 10}}, rotation = -90)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor boilerTFeedback annotation(
          Placement(visible = true, transformation(origin = {-32, 8}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.CompositeBlocks.Load load annotation(
          Placement(visible = true, transformation(origin = {80, 36}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      equation
        connect(boilerControl.y, boiler.powerInput) annotation(
          Line(points = {{-63, 58}, {-63, 8}}, color = {0, 0, 127}));
        connect(boilerRef.y, boilerControl.u_s) annotation(
          Line(points = {{-101, 58}, {-87, 58}}, color = {0, 0, 127}));
        connect(expansionTank.fluidPort, boiler.inlet) annotation(
          Line(points = {{-92, 0}, {-84.4, 0}, {-84.4, -0.2}, {-70.4, -0.2}}, color = {168, 168, 168}));
        connect(boiler.outlet, boilerTFeedback.inlet) annotation(
          Line(points = {{-50, -1.9984e-16}, {-36, -1.9984e-16}}, color = {168, 168, 168}));
        connect(boilerTFeedback.outlet, pump.inlet) annotation(
          Line(points = {{-28, 0}, {-18, 0}}, color = {168, 168, 168}));
        connect(boilerTFeedback.T, boilerControl.u_m) annotation(
          Line(points = {{-28, 10}, {-20, 10}, {-20, 14}, {-74, 14}, {-74, 46}}, color = {0, 0, 127}));
        connect(pump.outlet, s0.inlet) annotation(
          Line(points = {{10, -0.48}, {38, -0.48}}, color = {168, 168, 168}));
        connect(r0.outlet, boiler.inlet) annotation(
          Line(points = {{100, -20}, {100, -40}, {-70, -40}, {-70, 0}}, color = {168, 168, 168}));
        connect(s0.outlet, load.inlet) annotation(
          Line(points = {{54, -1.33227e-16}, {70, -1.33227e-16}, {70, 36}}, color = {168, 168, 168}));
        connect(load.outlet, r0.inlet) annotation(
          Line(points = {{90, 36}, {100, 36}, {100, -4}}, color = {168, 168, 168}));
        connect(load0to10.y, load.loadConsumptionRef) annotation(
          Line(points = {{65, 68}, {79, 68}, {79, 46}}, color = {0, 0, 127}));
        connect(loadValveRef.y, load.valveRef) annotation(
          Line(points = {{45, 40}, {45, 42}, {65, 42}}, color = {0, 0, 127}));
      protected
      end SingleLoadNetworkLoadBlock;
    end NetworkExamples;

    package MultiLoad
      extends Modelica.Icons.ExamplesPackage;

      model TwoLoadBranch
        import SI = Modelica.Units.SI;
        parameter SI.Length L_s1 = 1;
        parameter SI.Length L_s1_l1 = 1;
        parameter SI.Length L_s2 = 1;
        parameter SI.Length L_s2_l2 = 1;
        parameter SI.Length L_r1 = 1;
        parameter SI.Length L_l1_r1 = 1;
        parameter SI.Length L_r2 = 1;
        parameter SI.Length L_l2_r2 = 1;
        parameter SI.Length D_2in = 0.0508 "2 inches diameter";
        parameter SI.Length D_1_25in = 0.03175 "1 1/4 inches diameter";
        parameter SI.Length dWall = 0.003 "Pipe metal wall thickness";
        parameter SI.Length dIns = 0.1 "Pipe insulation thickness";
        parameter SI.ThermalConductivity lambda_pipe = 0.04 "Pipe insulation thermal conductivity";
        parameter SI.Length r_ext_2in = (D_2in/2) + dWall + dIns "External radius of 2inch pipe";
        parameter SI.Length r_int_2in = (D_2in/2) + dWall "Internal radius of 2inch pipe";
        parameter SI.Length r_ext_1_25in = (D_1_25in/2) + dWall + dIns "External radius of 2inch pipe";
        parameter SI.Length r_int_1_25in = (D_1_25in/2) + dWall "Internal radius of 2inch pipe";
        parameter SI.ThermalConductance U_2in = (2*lambda_pipe*Modelica.Constants.pi)/(log10(r_ext_2in/r_int_2in)) "Radial thermal conductance per unit meter between metal and ambient";
        parameter SI.ThermalConductance U_1_25in = 2*lambda_pipe*Modelica.Constants.pi/(log10(r_ext_1_25in/r_int_1_25in)) "Radial thermal conductance per unit meter between metal and ambient";
        final parameter Real loadProfile[24, 2] = [0, -5402.28604021960; 3600, -5459.69972268816; 7200, -5441.31233418516; 10800, -5347.12387471059; 14400, -5402.28604021960; 18000, -7678.56968632616; 21600, -26937.5204043724; 25200, -15965.4279570861; 28800, -14514.5504283511; 32400, -13626.3269878080; 36000, -12479.4042486125; 39600, -16022.1661844668; 43200, -13531.0878204190; 46800, -12742.8317328800; 50400, -11841.0991905797; 54000, -11676.9636042284; 57600, -14748.9333438404; 61200, -12061.6352767677; 64800, -13021.1192290806; 68400, -13151.8197885826; 72000, -12551.0024879262; 75600, -12029.2134325502; 79200, -6664.41139717885; 82800, -5048.04737191683];
        SimpleDistricHeating.Interfaces.FluidPortInlet inlet annotation(
          Placement(visible = true, transformation(origin = {-100, -20}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-100, -1.77636e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
          Placement(visible = true, transformation(origin = {-100, -60}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {100, -1.77636e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI s1(D = D_2in, L = L_s1, N = integer(floor(L_s1)*2), T_ext = 288.15, T_start(displayUnit = "K") = 343.15, UA = L_s1*U_2in, cf = 0.004, dWall = dWall, lambda = 45, rhomcm = 3.12e6, u_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {-68, -20}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.DiameterChangeLosses diameterChangeLosses4(D_i = D_2in, D_o = D_1_25in) annotation(
          Placement(visible = true, transformation(origin = {-60, 16}, extent = {{-8, -8}, {8, 8}}, rotation = 90)));
        SimpleDistricHeating.Components.PipeTI s1_l1(D = D_1_25in, L = L_s1_l1, N = integer(floor(L_s1_l1)*2), T_ext = 288.15, T_start(displayUnit = "degC") = 343.15, UA = L_s1_l1*U_1_25in, cf = 0.004, dWall = dWall, lambda = 45, rhomcm = 3.12e6, u_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {-60, 38}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor l1_T_in_sens annotation(
          Placement(visible = true, transformation(origin = {-67, 59}, extent = {{-9, -9}, {9, 9}}, rotation = 90)));
        Modelica.Blocks.Sources.Constant l1_returnT(k = 65) annotation(
          Placement(visible = true, transformation(origin = {-80, 94}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.CompositeBlocks.Load l1(Kv = 12, m_nom = 3.3, theta_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {-36, 88}, extent = {{-12, -12}, {12, 12}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI l1_r1(D = D_1_25in, L = L_l1_r1, N = integer(floor(L_l1_r1)*2), T_ext = 288.15, T_start(displayUnit = "K") = 338.15, UA = L_l1_r1*U_1_25in, cf = 0.004, dWall = dWall, lambda = 45, rhomcm = 3.12e6, u_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {-20, 38}, extent = {{-10, -10}, {10, 10}}, rotation = -90)));
        SimpleDistricHeating.Components.DiameterChangeLosses diameterChangeLosses5(D_i = D_2in, D_o = D_1_25in) annotation(
          Placement(visible = true, transformation(origin = {-20, 16}, extent = {{-8, -8}, {8, 8}}, rotation = 90)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor l1_T_out_sens annotation(
          Placement(visible = true, transformation(origin = {-13, 65}, extent = {{-9, -9}, {9, 9}}, rotation = -90)));
        SimpleDistricHeating.Components.PipeTI s2_l2(D = D_1_25in, L = L_s2_l2, N = integer(floor(L_s2_l2)*2), T_ext = 288.15, T_start(displayUnit = "K") = 343.15, UA = L_s2_l2*U_1_25in, cf = 0.004, dWall = dWall, lambda = 45, rhomcm = 3.12e6, u_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {40, 30}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor l2_T_in_sens annotation(
          Placement(visible = true, transformation(origin = {33, 55}, extent = {{-9, -9}, {9, 9}}, rotation = 90)));
        Components.PipeTI s2(D = D_2in, L = L_s2, N = integer(floor(L_s2)*2), T_ext = 288.15, T_start(displayUnit = "K") = 343.15, UA = U_2in*L_s2, cf = 0.004, dWall = dWall, lambda = 45, rhomcm = 3.12e6, u_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {32, -20}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.DiameterChangeLosses diameterChangeLosses7(D_i = D_2in, D_o = D_1_25in) annotation(
          Placement(visible = true, transformation(origin = {40, 14}, extent = {{-8, -8}, {8, 8}}, rotation = 90)));
        SimpleDistricHeating.Components.PipeTI l2_r2(D = D_1_25in, L = L_l2_r2, N = integer(floor(L_l2_r2)*2), T_ext = 288.15, T_start(displayUnit = "K") = 338.15, UA = L_l2_r2*U_1_25in, cf = 0.004, dWall = dWall, lambda = 45, rhomcm = 3.12e6, u_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {100, 30}, extent = {{-10, -10}, {10, 10}}, rotation = -90)));
        SimpleDistricHeating.Components.DiameterChangeLosses diameterChangeLosses6(D_i = D_2in, D_o = D_1_25in) annotation(
          Placement(visible = true, transformation(origin = {100, 12}, extent = {{-8, -8}, {8, 8}}, rotation = 90)));
        SimpleDistricHeating.Components.CompositeBlocks.Load l2(Kv = 12, m_nom = 3.3, theta_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {70, 88}, extent = {{-12, -12}, {12, 12}}, rotation = 0)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor l2_T_out_sens annotation(
          Placement(visible = true, transformation(origin = {107, 67}, extent = {{-9, -9}, {9, 9}}, rotation = -90)));
        Modelica.Blocks.Sources.Constant l2_returnT(k = 65) annotation(
          Placement(visible = true, transformation(origin = {24, 94}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Components.PipeTI r1(D = D_2in, L = L_r1, N = integer(floor(L_r1)*2), T_ext = 288.15, T_start(displayUnit = "K") = 338.15, UA = L_r1*U_2in, cf = 0.004, dWall = dWall, lambda = 45, rhomcm = 3.12e6, u_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {-40, -60}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        Components.PipeTI r2(D = D_2in, L = L_r2, N = integer(floor(L_r2)*2), T_ext = 288.15, T_start(displayUnit = "K") = 338.15, UA = U_2in*L_r2, cf = 0.004, dWall = dWall, lambda = 45, rhomcm = 3.12e6, u_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {46, -60}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        Modelica.Blocks.Sources.CombiTimeTable combiTimeTable(extrapolation = Modelica.Blocks.Types.Extrapolation.HoldLastPoint, fileName = "C:/Program Files/OpenModelica1.19.0-64bit/lib/omlibrary/SDH_Resources/loadProfileConsumption.mat", tableName = "U_avg", tableOnFile = true, timeEvents = Modelica.Blocks.Types.TimeEvents.NoTimeEvents, timeScale = 1) annotation(
          Placement(visible = true, transformation(origin = {-118, 128}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealOutput l1_out annotation(
          Placement(visible = true, transformation(origin = {170, 62}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-50, 110}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
        Modelica.Blocks.Interfaces.RealOutput l2_out annotation(
          Placement(visible = true, transformation(origin = {170, 22}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {90, 110}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
        Modelica.Blocks.Interfaces.RealOutput l1_in annotation(
          Placement(visible = true, transformation(origin = {170, 82}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-90, 110}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
        Modelica.Blocks.Interfaces.RealOutput l2_in annotation(
          Placement(visible = true, transformation(origin = {170, 42}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {50, 110}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
        Modelica.Blocks.Math.Gain gain(k = 1.5) annotation(
          Placement(visible = true, transformation(origin = {-66, 128}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      equation
        connect(inlet, s1.inlet) annotation(
          Line(points = {{-100, -20}, {-76, -20}}, color = {168, 168, 168}));
        connect(s1.outlet, diameterChangeLosses4.inlet) annotation(
          Line(points = {{-60, -20}, {-60, 10}}, color = {168, 168, 168}));
        connect(diameterChangeLosses4.outlet, s1_l1.inlet) annotation(
          Line(points = {{-60, 24}, {-60, 30}}, color = {168, 168, 168}));
        connect(s1_l1.outlet, l1_T_in_sens.inlet) annotation(
          Line(points = {{-60, 46}, {-60, 56}}, color = {168, 168, 168}));
        connect(l1_T_in_sens.outlet, l1.inlet) annotation(
          Line(points = {{-60, 62}, {-60, 88}, {-48, 88}}, color = {168, 168, 168}));
        connect(l1.outlet, l1_T_out_sens.inlet) annotation(
          Line(points = {{-24, 88}, {-20, 88}, {-20, 68}}, color = {168, 168, 168}));
        connect(l1_T_out_sens.outlet, l1_r1.inlet) annotation(
          Line(points = {{-20, 62}, {-20, 46}}, color = {168, 168, 168}));
        connect(l1_r1.outlet, diameterChangeLosses5.outlet) annotation(
          Line(points = {{-20, 30}, {-20, 24}}, color = {168, 168, 168}));
        connect(diameterChangeLosses5.inlet, r1.inlet) annotation(
          Line(points = {{-20, 10}, {-20, -60}, {-32, -60}}, color = {168, 168, 168}));
        connect(r1.outlet, outlet) annotation(
          Line(points = {{-48, -60}, {-100, -60}}, color = {168, 168, 168}));
        connect(s1.outlet, s2.inlet) annotation(
          Line(points = {{-60, -20}, {24, -20}}, color = {168, 168, 168}));
        connect(s2.outlet, diameterChangeLosses7.inlet) annotation(
          Line(points = {{40, -20}, {40, 8}}, color = {168, 168, 168}));
        connect(diameterChangeLosses7.outlet, s2_l2.inlet) annotation(
          Line(points = {{40, 21}, {40, 22}}, color = {168, 168, 168}));
        connect(s2_l2.outlet, l2_T_in_sens.inlet) annotation(
          Line(points = {{40, 38}, {40, 52}}, color = {168, 168, 168}));
        connect(l2_T_in_sens.outlet, l2.inlet) annotation(
          Line(points = {{40, 58}, {40, 88}, {58, 88}}, color = {168, 168, 168}));
        connect(l2.outlet, l2_T_out_sens.inlet) annotation(
          Line(points = {{82, 88}, {100, 88}, {100, 70}}, color = {168, 168, 168}));
        connect(l2_T_out_sens.outlet, l2_r2.inlet) annotation(
          Line(points = {{100, 64}, {100, 38}}, color = {168, 168, 168}));
        connect(l2_r2.outlet, diameterChangeLosses6.outlet) annotation(
          Line(points = {{100, 22}, {100, 19}}, color = {168, 168, 168}));
        connect(diameterChangeLosses6.inlet, r2.inlet) annotation(
          Line(points = {{100, 6}, {100, -60}, {54, -60}}, color = {168, 168, 168}));
        connect(r2.outlet, r1.inlet) annotation(
          Line(points = {{38, -60}, {-32, -60}}, color = {168, 168, 168}));
        connect(l1_returnT.y, l1.valveRef) annotation(
          Line(points = {{-68, 94}, {-52, 94}}, color = {0, 0, 127}));
        connect(l2_returnT.y, l2.valveRef) annotation(
          Line(points = {{36, 94}, {54, 94}}, color = {0, 0, 127}));
        connect(l2_T_in_sens.T, l2_in) annotation(
          Line(points = {{32, 58}, {64, 58}, {64, 42}, {170, 42}}, color = {0, 0, 127}));
        connect(l2_T_out_sens.T, l2_out) annotation(
          Line(points = {{108, 64}, {110, 64}, {110, 22}, {170, 22}}, color = {0, 0, 127}));
        connect(l1_T_out_sens.T, l1_out) annotation(
          Line(points = {{-12, 62}, {170, 62}}, color = {0, 0, 127}));
        connect(l1_T_in_sens.T, l1_in) annotation(
          Line(points = {{-68, 62}, {-66, 62}, {-66, 82}, {170, 82}}, color = {0, 0, 127}));
        connect(combiTimeTable.y[1], gain.u) annotation(
          Line(points = {{-107, 128}, {-78, 128}}, color = {0, 0, 127}));
        connect(gain.y, l1.loadConsumptionRef) annotation(
          Line(points = {{-54, 128}, {-36, 128}, {-36, 100}}, color = {0, 0, 127}));
        connect(gain.y, l2.loadConsumptionRef) annotation(
          Line(points = {{-54, 128}, {70, 128}, {70, 100}}, color = {0, 0, 127}));
        annotation(
          Icon(graphics = {Rectangle(origin = {-71, 0}, lineColor = {255, 0, 0}, fillColor = {255, 0, 0}, fillPattern = FillPattern.Solid, extent = {{-11, 6}, {11, -6}}), Rectangle(origin = {71, -2}, lineColor = {0, 0, 255}, fillColor = {0, 0, 255}, fillPattern = FillPattern.Solid, extent = {{-11, 6}, {11, -6}}), Polygon(origin = {30, 10}, fillColor = {204, 204, 204}, fillPattern = FillPattern.Solid, points = {{-30, 30}, {10, 30}, {30, 30}, {30, -30}, {-30, -30}, {-30, 10}, {-30, 30}}), Polygon(origin = {-30, 30}, fillColor = {204, 204, 204}, fillPattern = FillPattern.Solid, points = {{-30, -50}, {30, -50}, {30, 30}, {2, 30}, {-30, 30}, {-30, 30}, {-30, -50}}), Rectangle(origin = {-46, 46}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Rectangle(origin = {-46, 26}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Rectangle(origin = {-14, 26}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Rectangle(origin = {-46, 6}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Rectangle(origin = {-14, 6}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Rectangle(origin = {14, 26}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Rectangle(origin = {14, 6}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Rectangle(origin = {46, 26}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Rectangle(origin = {46, 6}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Rectangle(origin = {-14, 46}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Text(origin = {2, -60}, extent = {{-82, 24}, {82, -24}}, textString = "%name"), Text(origin = {-68, 84}, extent = {{-22, 8}, {22, -8}}, textString = "L1"), Text(origin = {70, 84}, extent = {{-22, 8}, {22, -8}}, textString = "L2")}),
          Diagram);
      end TwoLoadBranch;

      model TwoLoadBranchSimplified
        import SI = Modelica.Units.SI;
        parameter SI.Length L_s1 = 1;
        parameter SI.Length L_s1_l1 = 1;
        parameter SI.Length L_s2 = 1;
        parameter SI.Length L_s2_l2 = 1;
        parameter SI.Length L_r1 = 1;
        parameter SI.Length L_l1_r1 = 1;
        parameter SI.Length L_r2 = 1;
        parameter SI.Length L_l2_r2 = 1;
        parameter SI.Length D_2in = 0.0508 "2 inches diameter";
        parameter SI.Length D_1_25in = 0.03175 "1 1/4 inches diameter";
        parameter SI.Length dWall = 0.003 "Pipe metal wall thickness";
        parameter SI.Length dIns = 0.1 "Pipe insulation thickness";
        parameter SI.ThermalConductivity lambda_pipe = 0.04 "Pipe insulation thermal conductivity";
        parameter SI.Length r_ext_2in = (D_2in/2) + dWall + dIns "External radius of 2inch pipe";
        parameter SI.Length r_int_2in = (D_2in/2) + dWall "Internal radius of 2inch pipe";
        parameter SI.Length r_ext_1_25in = (D_1_25in/2) + dWall + dIns "External radius of 2inch pipe";
        parameter SI.Length r_int_1_25in = (D_1_25in/2) + dWall "Internal radius of 2inch pipe";
        parameter SI.ThermalConductance U_2in = (2*lambda_pipe*Modelica.Constants.pi)/(log10(r_ext_2in/r_int_2in)) "Radial thermal conductance per unit meter between metal and ambient";
        parameter SI.ThermalConductance U_1_25in = 2*lambda_pipe*Modelica.Constants.pi/(log10(r_ext_1_25in/r_int_1_25in)) "Radial thermal conductance per unit meter between metal and ambient";
        final parameter Real loadProfile[24, 2] = [0, -5402.28604021960; 3600, -5459.69972268816; 7200, -5441.31233418516; 10800, -5347.12387471059; 14400, -5402.28604021960; 18000, -7678.56968632616; 21600, -26937.5204043724; 25200, -15965.4279570861; 28800, -14514.5504283511; 32400, -13626.3269878080; 36000, -12479.4042486125; 39600, -16022.1661844668; 43200, -13531.0878204190; 46800, -12742.8317328800; 50400, -11841.0991905797; 54000, -11676.9636042284; 57600, -14748.9333438404; 61200, -12061.6352767677; 64800, -13021.1192290806; 68400, -13151.8197885826; 72000, -12551.0024879262; 75600, -12029.2134325502; 79200, -6664.41139717885; 82800, -5048.04737191683];
        SimpleDistricHeating.Interfaces.FluidPortInlet inlet annotation(
          Placement(visible = true, transformation(origin = {-100, -20}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-100, -1.77636e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        SimpleDistricHeating.Interfaces.FluidPortOutlet outlet annotation(
          Placement(visible = true, transformation(origin = {-100, -60}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {100, -1.77636e-15}, extent = {{-18, -18}, {18, 18}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI s1(D = D_2in, L = L_s1, N = 2, T_ext = 288.15, T_start(displayUnit = "K") = 343.15, UA = L_s1*U_2in, cf = 0.004, dWall = dWall, lambda = 45, rhomcm = 3.12e6, u_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {-68, -20}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.DiameterChangeLosses diameterChangeLosses4(D_i = D_2in, D_o = D_1_25in) annotation(
          Placement(visible = true, transformation(origin = {-60, 16}, extent = {{-8, -8}, {8, 8}}, rotation = 90)));
        SimpleDistricHeating.Components.PipeTI s1_l1(D = D_1_25in, L = L_s1_l1, N = 2, T_ext = 288.15, T_start(displayUnit = "degC") = 343.15, UA = L_s1_l1*U_1_25in, cf = 0.004, dWall = dWall, lambda = 45, rhomcm = 3.12e6, u_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {-60, 38}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor l1_T_in_sens annotation(
          Placement(visible = true, transformation(origin = {-67, 59}, extent = {{-9, -9}, {9, 9}}, rotation = 90)));
        Modelica.Blocks.Sources.Constant l1_returnT(k = 65) annotation(
          Placement(visible = true, transformation(origin = {-80, 94}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.CompositeBlocks.Load l1(Kv = 12, m_nom = 3.3, theta_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {-36, 88}, extent = {{-12, -12}, {12, 12}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI l1_r1(D = D_1_25in, L = L_l1_r1, N = 2, T_ext = 288.15, T_start(displayUnit = "K") = 338.15, UA = L_l1_r1*U_1_25in, cf = 0.004, dWall = dWall, lambda = 45, rhomcm = 3.12e6, u_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {-20, 38}, extent = {{-10, -10}, {10, 10}}, rotation = -90)));
        SimpleDistricHeating.Components.DiameterChangeLosses diameterChangeLosses5(D_i = D_2in, D_o = D_1_25in) annotation(
          Placement(visible = true, transformation(origin = {-20, 16}, extent = {{-8, -8}, {8, 8}}, rotation = 90)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor l1_T_out_sens annotation(
          Placement(visible = true, transformation(origin = {-13, 65}, extent = {{-9, -9}, {9, 9}}, rotation = -90)));
        SimpleDistricHeating.Components.PipeTI s2_l2(D = D_1_25in, L = L_s2_l2, N = 2, T_ext = 288.15, T_start(displayUnit = "K") = 343.15, UA = L_s2_l2*U_1_25in, cf = 0.004, dWall = dWall, lambda = 45, rhomcm = 3.12e6, u_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {40, 30}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor l2_T_in_sens annotation(
          Placement(visible = true, transformation(origin = {33, 55}, extent = {{-9, -9}, {9, 9}}, rotation = 90)));
        Components.PipeTI s2(D = D_2in, L = L_s2, N = 2, T_ext = 288.15, T_start(displayUnit = "K") = 343.15, UA = U_2in*L_s2, cf = 0.004, dWall = dWall, lambda = 45, rhomcm = 3.12e6, u_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {32, -20}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.DiameterChangeLosses diameterChangeLosses7(D_i = D_2in, D_o = D_1_25in) annotation(
          Placement(visible = true, transformation(origin = {40, 14}, extent = {{-8, -8}, {8, 8}}, rotation = 90)));
        SimpleDistricHeating.Components.PipeTI l2_r2(D = D_1_25in, L = L_l2_r2, N = 2, T_ext = 288.15, T_start(displayUnit = "K") = 338.15, UA = L_l2_r2*U_1_25in, cf = 0.004, dWall = dWall, lambda = 45, rhomcm = 3.12e6, u_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {100, 30}, extent = {{-10, -10}, {10, 10}}, rotation = -90)));
        SimpleDistricHeating.Components.DiameterChangeLosses diameterChangeLosses6(D_i = D_2in, D_o = D_1_25in) annotation(
          Placement(visible = true, transformation(origin = {100, 12}, extent = {{-8, -8}, {8, 8}}, rotation = 90)));
        SimpleDistricHeating.Components.CompositeBlocks.Load l2(Kv = 12, m_nom = 3.3, theta_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {70, 88}, extent = {{-12, -12}, {12, 12}}, rotation = 0)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor l2_T_out_sens annotation(
          Placement(visible = true, transformation(origin = {107, 67}, extent = {{-9, -9}, {9, 9}}, rotation = -90)));
        Modelica.Blocks.Sources.Constant l2_returnT(k = 65) annotation(
          Placement(visible = true, transformation(origin = {24, 94}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Components.PipeTI r1(D = D_2in, L = L_r1, N = 2, T_ext = 288.15, T_start(displayUnit = "K") = 338.15, UA = L_r1*U_2in, cf = 0.004, dWall = dWall, lambda = 45, rhomcm = 3.12e6, u_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {-40, -60}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        Components.PipeTI r2(D = D_2in, L = L_r2, N = 2, T_ext = 288.15, T_start(displayUnit = "K") = 338.15, UA = U_2in*L_r2, cf = 0.004, dWall = dWall, lambda = 45, rhomcm = 3.12e6, u_nom = 1) annotation(
          Placement(visible = true, transformation(origin = {46, -60}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        Modelica.Blocks.Sources.CombiTimeTable combiTimeTable(extrapolation = Modelica.Blocks.Types.Extrapolation.HoldLastPoint, fileName = "C:/Program Files/OpenModelica1.19.0-64bit/lib/omlibrary/SDH_Resources/loadProfileConsumption.mat", tableName = "U_avg", tableOnFile = true, timeEvents = Modelica.Blocks.Types.TimeEvents.NoTimeEvents, timeScale = 1) annotation(
          Placement(visible = true, transformation(origin = {-98, 128}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealOutput l1_out annotation(
          Placement(visible = true, transformation(origin = {170, 74}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-50, 110}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
        Modelica.Blocks.Interfaces.RealOutput l2_out annotation(
          Placement(visible = true, transformation(origin = {170, 46}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {90, 110}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
        Modelica.Blocks.Interfaces.RealOutput l1_in annotation(
          Placement(visible = true, transformation(origin = {170, 82}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-90, 110}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
        Modelica.Blocks.Interfaces.RealOutput l2_in annotation(
          Placement(visible = true, transformation(origin = {170, 54}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {50, 110}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
        Modelica.Blocks.Math.Gain gain(k = 1.5) annotation(
          Placement(visible = true, transformation(origin = {-66, 128}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealVectorOutput sl1_sec[2] annotation(
          Placement(visible = true, transformation(origin = {-126, 38}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {99, -29}, extent = {{-9, -9}, {9, 9}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealVectorOutput rl1_sec[2] annotation(
          Placement(visible = true, transformation(origin = {-126, 12}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {99, -47}, extent = {{-9, -9}, {9, 9}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealVectorOutput sl2_sec[2] annotation(
          Placement(visible = true, transformation(origin = {12, 30}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {99, -73}, extent = {{-9, -9}, {9, 9}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealVectorOutput rl2_sec[2] annotation(
          Placement(visible = true, transformation(origin = {130, 30}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {99, -91}, extent = {{-9, -9}, {9, 9}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealVectorOutput s1_sec[2] annotation(
          Placement(visible = true, transformation(origin = {-126, -14}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {99, 87}, extent = {{-9, -9}, {9, 9}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealVectorOutput s2_sec[2] annotation(
          Placement(visible = true, transformation(origin = {84, -20}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {99, 69}, extent = {{-9, -9}, {9, 9}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealVectorOutput r1_sec[2] annotation(
          Placement(visible = true, transformation(origin = {-40, -110}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {99, 47}, extent = {{-9, -9}, {9, 9}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealVectorOutput r2_sec[2] annotation(
          Placement(visible = true, transformation(origin = {46, -110}, extent = {{-20, -20}, {20, 20}}, rotation = 0), iconTransformation(origin = {99, 29}, extent = {{-9, -9}, {9, 9}}, rotation = 0)));
      equation
        connect(inlet, s1.inlet) annotation(
          Line(points = {{-100, -20}, {-76, -20}}, color = {168, 168, 168}));
        connect(s1.outlet, diameterChangeLosses4.inlet) annotation(
          Line(points = {{-60, -20}, {-60, 10}}, color = {168, 168, 168}));
        connect(diameterChangeLosses4.outlet, s1_l1.inlet) annotation(
          Line(points = {{-60, 24}, {-60, 30}}, color = {168, 168, 168}));
        connect(s1_l1.outlet, l1_T_in_sens.inlet) annotation(
          Line(points = {{-60, 46}, {-60, 56}}, color = {168, 168, 168}));
        connect(l1_T_in_sens.outlet, l1.inlet) annotation(
          Line(points = {{-60, 62}, {-60, 88}, {-48, 88}}, color = {168, 168, 168}));
        connect(l1.outlet, l1_T_out_sens.inlet) annotation(
          Line(points = {{-24, 88}, {-20, 88}, {-20, 68}}, color = {168, 168, 168}));
        connect(l1_T_out_sens.outlet, l1_r1.inlet) annotation(
          Line(points = {{-20, 62}, {-20, 46}}, color = {168, 168, 168}));
        connect(l1_r1.outlet, diameterChangeLosses5.outlet) annotation(
          Line(points = {{-20, 30}, {-20, 24}}, color = {168, 168, 168}));
        connect(diameterChangeLosses5.inlet, r1.inlet) annotation(
          Line(points = {{-20, 10}, {-20, -60}, {-32, -60}}, color = {168, 168, 168}));
        connect(r1.outlet, outlet) annotation(
          Line(points = {{-48, -60}, {-100, -60}}, color = {168, 168, 168}));
        connect(s1.outlet, s2.inlet) annotation(
          Line(points = {{-60, -20}, {24, -20}}, color = {168, 168, 168}));
        connect(s2.outlet, diameterChangeLosses7.inlet) annotation(
          Line(points = {{40, -20}, {40, 8}}, color = {168, 168, 168}));
        connect(diameterChangeLosses7.outlet, s2_l2.inlet) annotation(
          Line(points = {{40, 21}, {40, 22}}, color = {168, 168, 168}));
        connect(s2_l2.outlet, l2_T_in_sens.inlet) annotation(
          Line(points = {{40, 38}, {40, 52}}, color = {168, 168, 168}));
        connect(l2_T_in_sens.outlet, l2.inlet) annotation(
          Line(points = {{40, 58}, {40, 88}, {58, 88}}, color = {168, 168, 168}));
        connect(l2.outlet, l2_T_out_sens.inlet) annotation(
          Line(points = {{82, 88}, {100, 88}, {100, 70}}, color = {168, 168, 168}));
        connect(l2_T_out_sens.outlet, l2_r2.inlet) annotation(
          Line(points = {{100, 64}, {100, 38}}, color = {168, 168, 168}));
        connect(l2_r2.outlet, diameterChangeLosses6.outlet) annotation(
          Line(points = {{100, 22}, {100, 19}}, color = {168, 168, 168}));
        connect(diameterChangeLosses6.inlet, r2.inlet) annotation(
          Line(points = {{100, 6}, {100, -60}, {54, -60}}, color = {168, 168, 168}));
        connect(r2.outlet, r1.inlet) annotation(
          Line(points = {{38, -60}, {-32, -60}}, color = {168, 168, 168}));
        connect(l1_returnT.y, l1.valveRef) annotation(
          Line(points = {{-68, 94}, {-52, 94}}, color = {0, 0, 127}));
        connect(l2_returnT.y, l2.valveRef) annotation(
          Line(points = {{36, 94}, {54, 94}}, color = {0, 0, 127}));
        connect(l2_T_in_sens.T, l2_in) annotation(
          Line(points = {{32, 58}, {64, 58}, {64, 54}, {170, 54}}, color = {0, 0, 127}));
        connect(l2_T_out_sens.T, l2_out) annotation(
          Line(points = {{108, 64}, {110, 64}, {110, 46}, {170, 46}}, color = {0, 0, 127}));
        connect(l1_T_out_sens.T, l1_out) annotation(
          Line(points = {{-12, 62}, {79, 62}, {79, 74}, {170, 74}}, color = {0, 0, 127}));
        connect(l1_T_in_sens.T, l1_in) annotation(
          Line(points = {{-68, 62}, {-66, 62}, {-66, 82}, {170, 82}}, color = {0, 0, 127}));
        connect(combiTimeTable.y[1], gain.u) annotation(
          Line(points = {{-86, 128}, {-78, 128}}, color = {0, 0, 127}));
        connect(gain.y, l1.loadConsumptionRef) annotation(
          Line(points = {{-54, 128}, {-36, 128}, {-36, 100}}, color = {0, 0, 127}));
        connect(gain.y, l2.loadConsumptionRef) annotation(
          Line(points = {{-54, 128}, {70, 128}, {70, 100}}, color = {0, 0, 127}));
        connect(l1_r1.section_T, rl1_sec) annotation(
          Line(points = {{-18, 38}, {0, 38}, {0, 12}, {-126, 12}}, color = {0, 0, 127}, thickness = 0.5));
        connect(s2_l2.section_T, sl2_sec) annotation(
          Line(points = {{38, 30}, {12, 30}}, color = {0, 0, 127}, thickness = 0.5));
        connect(l2_r2.section_T, rl2_sec) annotation(
          Line(points = {{102, 30}, {130, 30}}, color = {0, 0, 127}, thickness = 0.5));
        connect(s1.section_T, s1_sec) annotation(
          Line(points = {{-68, -18}, {-68, -14}, {-126, -14}}, color = {0, 0, 127}, thickness = 0.5));
        connect(s2.section_T, s2_sec) annotation(
          Line(points = {{32, -18}, {32, -20}, {84, -20}}, color = {0, 0, 127}, thickness = 0.5));
        connect(s1_l1.section_T, sl1_sec) annotation(
          Line(points = {{-62, 38}, {-126, 38}}, color = {0, 0, 127}, thickness = 0.5));
        connect(r1.section_T, r1_sec) annotation(
          Line(points = {{-40, -62}, {-40, -110}}, color = {0, 0, 127}, thickness = 0.5));
        connect(r2.section_T, r2_sec) annotation(
          Line(points = {{46, -62}, {46, -110}}, color = {0, 0, 127}, thickness = 0.5));
        annotation(
          Icon(graphics = {Rectangle(origin = {-71, 0}, lineColor = {255, 0, 0}, fillColor = {255, 0, 0}, fillPattern = FillPattern.Solid, extent = {{-11, 6}, {11, -6}}), Rectangle(origin = {71, -2}, lineColor = {0, 0, 255}, fillColor = {0, 0, 255}, fillPattern = FillPattern.Solid, extent = {{-11, 6}, {11, -6}}), Polygon(origin = {30, 10}, fillColor = {204, 204, 204}, fillPattern = FillPattern.Solid, points = {{-30, 30}, {10, 30}, {30, 30}, {30, -30}, {-30, -30}, {-30, 10}, {-30, 30}}), Polygon(origin = {-30, 30}, fillColor = {204, 204, 204}, fillPattern = FillPattern.Solid, points = {{-30, -50}, {30, -50}, {30, 30}, {2, 30}, {-30, 30}, {-30, 30}, {-30, -50}}), Rectangle(origin = {-46, 46}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Rectangle(origin = {-46, 26}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Rectangle(origin = {-14, 26}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Rectangle(origin = {-46, 6}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Rectangle(origin = {-14, 6}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Rectangle(origin = {14, 26}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Rectangle(origin = {14, 6}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Rectangle(origin = {46, 26}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Rectangle(origin = {46, 6}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Rectangle(origin = {-14, 46}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-6, 6}, {6, -6}}), Text(origin = {-2, -52}, extent = {{-82, 24}, {82, -24}}, textString = "%name"), Text(origin = {-68, 84}, extent = {{-22, 8}, {22, -8}}, textString = "L1"), Text(origin = {70, 84}, extent = {{-22, 8}, {22, -8}}, textString = "L2")}),
          Diagram);
      end TwoLoadBranchSimplified;

      model Aroma_sim
        extends Modelica.Icons.ExamplesPackage;
        import SI = Modelica.Units.SI;
        final parameter SI.Length D_2in = 0.0508 "2 inches diameter";
        final parameter SI.Length dWall = 0.003 "Pipe metal wall thickness";
        final parameter SI.Length dIns = 0.2 "Pipe insulation thickness";
        final parameter SI.ThermalConductivity lambda_pipe = 0.02 "Pipe insulation thermal conductivity";
        final parameter SI.Length r_ext_2in = (D_2in/2) + dWall + dIns "External radius of 2inch pipe";
        final parameter SI.Length r_int_2in = (D_2in/2) + dWall "Internal radius of 2inch pipe";
        final parameter SI.ThermalConductance U_2in = (2*lambda_pipe*Modelica.Constants.pi)/(log(r_ext_2in/r_int_2in)) "Radial thermal conductance per unit meter between metal and ambient";
        SimpleDistricHeating.Components.PressureAccumulator EXP_VESSEL(p = 499999.9999999999) annotation(
          Placement(visible = true, transformation(origin = {-240, 46}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        SimpleDistricHeating.Components.CompositeBlocks.Boiler BOILER(T_vol = 353.15, V = 0.16) annotation(
          Placement(visible = true, transformation(origin = {-188, 34}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI s01(D = 0.107, L = 500, T_start(displayUnit = "degC") = 353.15, allowFlowReversal = false) annotation(
          Placement(visible = true, transformation(origin = {0, 48}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.CompositeBlocks.Load C1 annotation(
          Placement(visible = true, transformation(origin = {86, 84}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PumpDifferentialPressure PUMP(dp = 499999.9999999999) annotation(
          Placement(visible = true, transformation(origin = {-101, 53}, extent = {{-13, -13}, {13, 13}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI s12(D = 0.107, L = 282.8, T_start(displayUnit = "degC") = 353.15) annotation(
          Placement(visible = true, transformation(origin = {68, 48}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI r10(D = 0.107, L = 500, T_start(displayUnit = "degC"), allowFlowReversal = false) annotation(
          Placement(visible = true, transformation(origin = {8, 4}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.PipeTI r21(D = 0.107, L = 282.8, T_start(displayUnit = "degC")) annotation(
          Placement(visible = true, transformation(origin = {74, 4}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor r_T_sens annotation(
          Placement(visible = true, transformation(origin = {-116, -4}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor s_T_sens annotation(
          Placement(visible = true, transformation(origin = {-142, 56}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealOutput T_ret annotation(
          Placement(visible = true, transformation(origin = {-133, -7}, extent = {{7, -7}, {-7, 7}}, rotation = 0), iconTransformation(origin = {-74, -38}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealOutput P_boiler_out annotation(
          Placement(transformation(origin = {-170, 66}, extent = {{-8, -8}, {8, 8}}), iconTransformation(origin = {156, 126}, extent = {{-10, -10}, {10, 10}})));
        Modelica.Blocks.Interfaces.RealOutput T_boiler_out annotation(
          Placement(transformation(origin = {-126, 64}, extent = {{-6, -6}, {6, 6}}), iconTransformation(extent = {{-10, -10}, {10, 10}})));
        SimpleDistricHeating.Components.Sensors.MassFlowRateSensor mfr_mand annotation(
          Placement(visible = true, transformation(origin = {-36, 56}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor T_mand annotation(
          Placement(visible = true, transformation(origin = {-66, 56}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealOutput T_supply annotation(
          Placement(visible = true, transformation(origin = {-52, 68}, extent = {{-6, -6}, {6, 6}}, rotation = 0), iconTransformation(origin = {-76, 58}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealOutput mfr_supply annotation(
          Placement(visible = true, transformation(origin = {-19, 67}, extent = {{-7, -7}, {7, 7}}, rotation = 0), iconTransformation(origin = {-50, 40}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.Sensors.MassFlowRateSensor mfr_rit annotation(
          Placement(visible = true, transformation(origin = {-62, -4}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        Modelica.Blocks.Interfaces.RealOutput mfr_ret annotation(
          Placement(visible = true, transformation(origin = {-79, -7}, extent = {{7, -7}, {-7, 7}}, rotation = 0), iconTransformation(origin = {-112, -96}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI s34(D = 0.083, L = 282.8, T_start(displayUnit = "degC") = 353.15) annotation(
          Placement(visible = true, transformation(origin = {176, 48}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI r43(D = 0.083, L = 282.8, T_start(displayUnit = "degC")) annotation(
          Placement(visible = true, transformation(origin = {182, 4}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.CompositeBlocks.Load C2 annotation(
          Placement(visible = true, transformation(origin = {146, 84}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI r32(D = 0.083, L = 500, T_start(displayUnit = "degC")) annotation(
          Placement(visible = true, transformation(origin = {126, 4}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.PipeTI s23(D = 0.083, L = 500, T_start(displayUnit = "degC") = 353.15) annotation(
          Placement(visible = true, transformation(origin = {118, 48}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.CompositeBlocks.Load C3 annotation(
          Placement(visible = true, transformation(origin = {258, 84}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI r54(D = 0.07, L = 400, T_start(displayUnit = "degC")) annotation(
          Placement(visible = true, transformation(origin = {246, 4}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.PipeTI s45(D = 0.07, L = 400, T_start(displayUnit = "degC") = 353.15) annotation(
          Placement(visible = true, transformation(origin = {238, 48}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI r76(D = 0.083, L = 500, T_start(displayUnit = "degC")) annotation(
          Placement(visible = true, transformation(origin = {162, 128}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.PipeTI r61(D = 0.107, L = 282.8, T_start(displayUnit = "degC")) annotation(
          Placement(visible = true, transformation(origin = {84, 128}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.PipeTI s16(D = 0.107, L = 282.8, T_start(displayUnit = "degC") = 353.15) annotation(
          Placement(visible = true, transformation(origin = {78, 156}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.CompositeBlocks.Load C4 annotation(
          Placement(visible = true, transformation(origin = {104, 184}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI s67(D = 0.083, L = 500, T_start(displayUnit = "degC") = 353.15) annotation(
          Placement(visible = true, transformation(origin = {154, 156}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.CompositeBlocks.Load C5 annotation(
          Placement(visible = true, transformation(origin = {254, 184}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI r87(D = 0.07, L = 600, T_start(displayUnit = "degC")) annotation(
          Placement(visible = true, transformation(origin = {234, 128}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.PipeTI s78(D = 0.07, L = 600, T_start(displayUnit = "degC") = 353.15) annotation(
          Placement(visible = true, transformation(origin = {228, 156}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI s47(D = 0.083, L = 282.8, T_start(displayUnit = "degC") = 353.15, allowFlowReversal = true) annotation(
          Placement(visible = true, transformation(origin = {194, 90}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
        SimpleDistricHeating.Components.PipeTI r74(D = 0.083, L = 282.8, T_start(displayUnit = "degC"), allowFlowReversal = true) annotation(
          Placement(visible = true, transformation(origin = {214, 88}, extent = {{-10, -10}, {10, 10}}, rotation = 270)));
        Modelica.Blocks.Interfaces.RealInput T_boiler_ref annotation(
          Placement(visible = true, transformation(origin = {-213, 73}, extent = {{-9, -9}, {9, 9}}, rotation = 0), iconTransformation(origin = {-212, 100}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealInput P_load1 annotation(
          Placement(visible = true, transformation(origin = {70, 102}, extent = {{-12, -12}, {12, 12}}, rotation = 0), iconTransformation(origin = {-98, 184}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealInput P_load2 annotation(
          Placement(visible = true, transformation(origin = {130, 102}, extent = {{-12, -12}, {12, 12}}, rotation = 0), iconTransformation(origin = {-98, 184}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealInput P_load3 annotation(
          Placement(visible = true, transformation(origin = {242, 102}, extent = {{-12, -12}, {12, 12}}, rotation = 0), iconTransformation(origin = {-98, 184}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealInput P_load4 annotation(
          Placement(visible = true, transformation(origin = {90, 202}, extent = {{-12, -12}, {12, 12}}, rotation = 0), iconTransformation(origin = {-98, 184}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealInput P_load5 annotation(
          Placement(visible = true, transformation(origin = {240, 202}, extent = {{-12, -12}, {12, 12}}, rotation = 0), iconTransformation(origin = {-98, 184}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealVectorOutput Ts_load[5] annotation(
          Placement(visible = true, transformation(origin = {313, 117}, extent = {{-15, -15}, {15, 15}}, rotation = 0), iconTransformation(origin = {368, 86}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealVectorOutput Tr_load[5] annotation(
          Placement(visible = true, transformation(origin = {314, 64}, extent = {{-16, -16}, {16, 16}}, rotation = 0), iconTransformation(origin = {308, 82}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealVectorOutput mfr_load[5] annotation(
          Placement(visible = true, transformation(origin = {314, 26}, extent = {{-16, -16}, {16, 16}}, rotation = 0), iconTransformation(origin = {312, 32}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
      equation
        connect(s01.outlet, s12.inlet) annotation(
          Line(points = {{8, 48}, {60, 48}}, color = {168, 168, 168}));
        connect(r_T_sens.outlet, BOILER.inlet) annotation(
          Line(points = {{-120, 4}, {-203, 4}, {-203, 50}}, color = {168, 168, 168}));
        connect(s_T_sens.outlet, PUMP.inlet) annotation(
          Line(points = {{-138, 48}, {-114, 48}}, color = {168, 168, 168}));
        connect(s_T_sens.T, BOILER.temperatureFeedback) annotation(
          Line(points = {{-138, 58}, {-138, 23}, {-174, 23}}, color = {0, 0, 127}));
        connect(r21.outlet, r10.inlet) annotation(
          Line(points = {{66, 4}, {16, 4}}, color = {168, 168, 168}));
        connect(T_ret, r_T_sens.T) annotation(
          Line(points = {{-133, -7}, {-130, -7}, {-130, -6}, {-120, -6}}, color = {0, 0, 127}));
        connect(T_boiler_out, s_T_sens.T) annotation(
          Line(points = {{-126, 64}, {-138, 64}, {-138, 58}}, color = {0, 0, 127}));
        connect(r_T_sens.outlet, EXP_VESSEL.fluidPort) annotation(
          Line(points = {{-120, 4}, {-240, 4}, {-240, 23}}, color = {168, 168, 168}));
        connect(T_mand.outlet, mfr_mand.inlet) annotation(
          Line(points = {{-62, 48}, {-40, 48}}, color = {168, 168, 168}));
        connect(mfr_mand.outlet, s01.inlet) annotation(
          Line(points = {{-32, 48}, {-8, 48}}, color = {168, 168, 168}));
        connect(T_mand.T, T_supply) annotation(
          Line(points = {{-62, 58}, {-62, 68}, {-52, 68}}, color = {0, 0, 127}));
        connect(mfr_mand.m_flow, mfr_supply) annotation(
          Line(points = {{-32, 58}, {-32, 67}, {-19, 67}}, color = {0, 0, 127}));
        connect(r10.outlet, mfr_rit.inlet) annotation(
          Line(points = {{0, 4}, {-58, 4}}, color = {168, 168, 168}));
        connect(mfr_rit.outlet, r_T_sens.inlet) annotation(
          Line(points = {{-66, 4}, {-112, 4}}, color = {168, 168, 168}));
        connect(mfr_rit.m_flow, mfr_ret) annotation(
          Line(points = {{-66, -6}, {-74, -6}, {-74, -7}, {-79, -7}}, color = {0, 0, 127}));
        connect(s23.outlet, s34.inlet) annotation(
          Line(points = {{126, 48}, {168, 48}}, color = {168, 168, 168}));
        connect(C2.outlet, r32.inlet) annotation(
          Line(points = {{156, 84}, {156, 4}, {134, 4}}, color = {168, 168, 168}));
        connect(r43.outlet, r32.inlet) annotation(
          Line(points = {{174, 4}, {134, 4}}, color = {168, 168, 168}));
        connect(s12.outlet, s23.inlet) annotation(
          Line(points = {{76, 48}, {110, 48}}, color = {168, 168, 168}));
        connect(r32.outlet, r21.inlet) annotation(
          Line(points = {{118, 4}, {82, 4}}, color = {168, 168, 168}));
        connect(s45.outlet, C3.inlet) annotation(
          Line(points = {{246, 48}, {248, 48}, {248, 84}}, color = {168, 168, 168}));
        connect(C3.outlet, r54.inlet) annotation(
          Line(points = {{268, 84}, {268, 4}, {254, 4}}, color = {168, 168, 168}));
        connect(s34.outlet, s45.inlet) annotation(
          Line(points = {{184, 48}, {230, 48}}, color = {168, 168, 168}));
        connect(r54.outlet, r43.inlet) annotation(
          Line(points = {{238, 4}, {190, 4}}, color = {168, 168, 168}));
        connect(C4.outlet, r61.inlet) annotation(
          Line(points = {{114, 184}, {114, 128}, {92, 128}}, color = {168, 168, 168}));
        connect(s16.outlet, C4.inlet) annotation(
          Line(points = {{86, 156}, {94, 156}, {94, 184}}, color = {168, 168, 168}));
        connect(s16.outlet, s67.inlet) annotation(
          Line(points = {{86, 156}, {146, 156}}, color = {168, 168, 168}));
        connect(r76.outlet, r61.inlet) annotation(
          Line(points = {{154, 128}, {92, 128}}, color = {168, 168, 168}));
        connect(C5.outlet, r87.inlet) annotation(
          Line(points = {{264, 184}, {264, 128}, {242, 128}}, color = {168, 168, 168}));
        connect(s78.outlet, C5.inlet) annotation(
          Line(points = {{236, 156}, {244, 156}, {244, 184}}, color = {168, 168, 168}));
        connect(s67.outlet, s78.inlet) annotation(
          Line(points = {{162, 156}, {220, 156}}, color = {168, 168, 168}));
        connect(r87.outlet, r76.inlet) annotation(
          Line(points = {{226, 128}, {170, 128}}, color = {168, 168, 168}));
        connect(s01.outlet, s16.inlet) annotation(
          Line(points = {{8, 48}, {8, 156}, {70, 156}}, color = {168, 168, 168}));
        connect(s34.outlet, s34.outlet) annotation(
          Line(points = {{184, 48}, {184, 48}}, color = {168, 168, 168}));
        connect(s34.outlet, s47.inlet) annotation(
          Line(points = {{184, 48}, {194, 48}, {194, 82}}, color = {168, 168, 168}));
        connect(r74.outlet, r43.inlet) annotation(
          Line(points = {{214, 80}, {214, 4}, {190, 4}}, color = {168, 168, 168}));
        connect(r61.outlet, r10.inlet) annotation(
          Line(points = {{76, 128}, {38, 128}, {38, 4}, {16, 4}}, color = {168, 168, 168}));
        connect(s12.outlet, C1.inlet) annotation(
          Line(points = {{76, 48}, {76, 84}}, color = {168, 168, 168}));
        connect(C1.outlet, r21.inlet) annotation(
          Line(points = {{96, 84}, {96, 4}, {82, 4}}, color = {168, 168, 168}));
        connect(s23.outlet, C2.inlet) annotation(
          Line(points = {{126, 48}, {136, 48}, {136, 84}}, color = {168, 168, 168}));
        connect(s47.outlet, s78.inlet) annotation(
          Line(points = {{194, 98}, {194, 156}, {220, 156}}, color = {168, 168, 168}));
        connect(r87.outlet, r74.inlet) annotation(
          Line(points = {{226, 128}, {214, 128}, {214, 96}}, color = {168, 168, 168}));
        connect(T_boiler_ref, BOILER.TemperatureReference) annotation(
          Line(points = {{-213, 73}, {-196, 73}, {-196, 56}}, color = {0, 0, 127}));
        connect(P_load1, C1.loadConsumptionRef) annotation(
          Line(points = {{70, 102}, {86, 102}, {86, 94}}, color = {0, 0, 127}));
        connect(P_load2, C2.loadConsumptionRef) annotation(
          Line(points = {{130, 102}, {146, 102}, {146, 94}}, color = {0, 0, 127}));
        connect(P_load3, C3.loadConsumptionRef) annotation(
          Line(points = {{242, 102}, {258, 102}, {258, 94}}, color = {0, 0, 127}));
        connect(P_load4, C4.loadConsumptionRef) annotation(
          Line(points = {{90, 202}, {104, 202}, {104, 194}}, color = {0, 0, 127}));
        connect(P_load5, C5.loadConsumptionRef) annotation(
          Line(points = {{240, 202}, {254, 202}, {254, 194}}, color = {0, 0, 127}));
        connect(PUMP.outlet, T_mand.inlet) annotation(
          Line(points = {{-88, 48}, {-70, 48}}, color = {168, 168, 168}));
        connect(BOILER.outlet, s_T_sens.inlet) annotation(
          Line(points = {{-172, 48}, {-146, 48}}, color = {168, 168, 168}));
        connect(C1.Ts_l, Ts_load[1]) annotation(
          Line(points = {{98, 90}, {98, 118}, {313, 118}, {313, 117}}, color = {0, 0, 127}));
        connect(C2.Ts_l, Ts_load[2]) annotation(
          Line(points = {{158, 90}, {158, 118}, {313, 118}, {313, 117}}, color = {0, 0, 127}));
        connect(C3.Ts_l, Ts_load[3]) annotation(
          Line(points = {{270, 90}, {270, 118}, {313, 118}, {313, 117}}, color = {0, 0, 127}));
        connect(C4.Ts_l, Ts_load[4]) annotation(
          Line(points = {{116, 190}, {116, 236}, {314, 236}, {314, 118}}, color = {0, 0, 127}));
        connect(C5.Ts_l, Ts_load[5]) annotation(
          Line(points = {{266, 190}, {266, 236}, {314, 236}, {314, 118}}, color = {0, 0, 127}));
        connect(C1.Tr_l, Tr_load[1]) annotation(
          Line(points = {{98, 78}, {100, 78}, {100, 64}, {314, 64}}, color = {0, 0, 127}));
        connect(C2.Tr_l, Tr_load[2]) annotation(
          Line(points = {{158, 78}, {160, 78}, {160, 64}, {314, 64}}, color = {0, 0, 127}));
        connect(C3.Tr_l, Tr_load[3]) annotation(
          Line(points = {{270, 78}, {272, 78}, {272, 64}, {314, 64}}, color = {0, 0, 127}));
        connect(C4.Tr_l, Tr_load[4]) annotation(
          Line(points = {{116, 178}, {118, 178}, {118, 64}, {314, 64}}, color = {0, 0, 127}));
        connect(C5.Tr_l, Tr_load[5]) annotation(
          Line(points = {{266, 178}, {278, 178}, {278, 64}, {314, 64}}, color = {0, 0, 127}));
        connect(C1.mfr_l, mfr_load[1]) annotation(
          Line(points = {{86, 72}, {86, 26}, {314, 26}}, color = {0, 0, 127}));
        connect(C2.mfr_l, mfr_load[2]) annotation(
          Line(points = {{146, 72}, {146, 26}, {314, 26}}, color = {0, 0, 127}));
        connect(C3.mfr_l, mfr_load[3]) annotation(
          Line(points = {{258, 72}, {258, 26}, {314, 26}}, color = {0, 0, 127}));
        connect(C4.mfr_l, mfr_load[4]) annotation(
          Line(points = {{104, 172}, {104, 26}, {314, 26}}, color = {0, 0, 127}));
        connect(C5.mfr_l, mfr_load[5]) annotation(
          Line(points = {{254, 172}, {278, 172}, {278, 26}, {314, 26}}, color = {0, 0, 127}));
        connect(BOILER.P_boiler, P_boiler_out) annotation(
          Line(points = {{-182, 54}, {-182, 66}, {-170, 66}}, color = {0, 0, 127}));
        annotation(
          Diagram(coordinateSystem(extent = {{-500, -500}, {500, 500}})),
          Icon(coordinateSystem(extent = {{-500, -500}, {500, 500}})));
      end Aroma_sim;

      model Aroma_mod
        extends Modelica.Icons.ExamplesPackage;
        import SI = Modelica.Units.SI;
        final parameter SI.Length D_2in = 0.0508 "2 inches diameter";
        final parameter SI.Length dWall = 0.003 "Pipe metal wall thickness";
        final parameter SI.Length dIns = 0.2 "Pipe insulation thickness";
        final parameter SI.ThermalConductivity lambda_pipe = 0.02 "Pipe insulation thermal conductivity";
        final parameter SI.Length r_ext_2in = (D_2in/2) + dWall + dIns "External radius of 2inch pipe";
        final parameter SI.Length r_int_2in = (D_2in/2) + dWall "Internal radius of 2inch pipe";
        final parameter SI.ThermalConductance U_2in = (2*lambda_pipe*Modelica.Constants.pi)/(log(r_ext_2in/r_int_2in)) "Radial thermal conductance per unit meter between metal and ambient";
        SimpleDistricHeating.Components.PressureAccumulator EXP_VESSEL(p = 499999.9999999999) annotation(
          Placement(visible = true, transformation(origin = {-240, 46}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        SimpleDistricHeating.Components.CompositeBlocks.Boiler BOILER(T_vol = 353.15, V = 0.16) annotation(
          Placement(visible = true, transformation(origin = {-188, 34}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI s01(D = 0.107, L = 500, T_start(displayUnit = "degC") = 353.15, allowFlowReversal = false) annotation(
          Placement(visible = true, transformation(origin = {0, 48}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.CompositeBlocks.Load C1 annotation(
          Placement(visible = true, transformation(origin = {86, 84}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PumpDifferentialPressure PUMP(dp = 499999.9999999999) annotation(
          Placement(visible = true, transformation(origin = {-101, 53}, extent = {{-13, -13}, {13, 13}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI s12(D = 0.107, L = 282.8, T_start(displayUnit = "degC") = 353.15) annotation(
          Placement(visible = true, transformation(origin = {68, 48}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI r10(D = 0.107, L = 500, T_start(displayUnit = "degC"), allowFlowReversal = false) annotation(
          Placement(visible = true, transformation(origin = {8, 4}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.PipeTI r21(D = 0.107, L = 282.8, T_start(displayUnit = "degC")) annotation(
          Placement(visible = true, transformation(origin = {74, 4}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor r_T_sens annotation(
          Placement(visible = true, transformation(origin = {-116, -4}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor s_T_sens annotation(
          Placement(visible = true, transformation(origin = {-142, 56}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealOutput T_ret annotation(
          Placement(visible = true, transformation(origin = {-133, -7}, extent = {{7, -7}, {-7, 7}}, rotation = 0), iconTransformation(origin = {-74, -38}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealOutput P_boiler_out annotation(
          Placement(visible = true, transformation(origin = {-170, 66}, extent = {{-8, -8}, {8, 8}}, rotation = 0), iconTransformation(origin = {156, 126}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealOutput T_boiler_out annotation(
          Placement(visible = true, transformation(origin = {-126, 64}, extent = {{-6, -6}, {6, 6}}, rotation = 0), iconTransformation(extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.Sensors.MassFlowRateSensor mfr_mand annotation(
          Placement(visible = true, transformation(origin = {-36, 56}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.Sensors.TemperatureSensor T_mand annotation(
          Placement(visible = true, transformation(origin = {-66, 56}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealOutput T_supply annotation(
          Placement(visible = true, transformation(origin = {-52, 68}, extent = {{-6, -6}, {6, 6}}, rotation = 0), iconTransformation(origin = {-76, 58}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealOutput mfr_supply annotation(
          Placement(visible = true, transformation(origin = {-19, 67}, extent = {{-7, -7}, {7, 7}}, rotation = 0), iconTransformation(origin = {-50, 40}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.Sensors.MassFlowRateSensor mfr_rit annotation(
          Placement(visible = true, transformation(origin = {-62, -4}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        Modelica.Blocks.Interfaces.RealOutput mfr_ret annotation(
          Placement(visible = true, transformation(origin = {-79, -7}, extent = {{7, -7}, {-7, 7}}, rotation = 0), iconTransformation(origin = {-112, -96}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI s34(D = 0.083, L = 282.8, T_start(displayUnit = "degC") = 353.15) annotation(
          Placement(visible = true, transformation(origin = {176, 48}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI r43(D = 0.083, L = 282.8, T_start(displayUnit = "degC")) annotation(
          Placement(visible = true, transformation(origin = {182, 4}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.CompositeBlocks.Load C2 annotation(
          Placement(visible = true, transformation(origin = {146, 84}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI r32(D = 0.083, L = 500, T_start(displayUnit = "degC")) annotation(
          Placement(visible = true, transformation(origin = {126, 4}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.PipeTI s23(D = 0.083, L = 500, T_start(displayUnit = "degC") = 353.15) annotation(
          Placement(visible = true, transformation(origin = {118, 48}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.CompositeBlocks.Load C3 annotation(
          Placement(visible = true, transformation(origin = {258, 84}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI r54(D = 0.07, L = 400, T_start(displayUnit = "degC")) annotation(
          Placement(visible = true, transformation(origin = {246, 4}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.PipeTI s45(D = 0.07, L = 400, T_start(displayUnit = "degC") = 353.15) annotation(
          Placement(visible = true, transformation(origin = {238, 48}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI r76(D = 0.083, L = 500, T_start(displayUnit = "degC")) annotation(
          Placement(visible = true, transformation(origin = {162, 128}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.PipeTI r61(D = 0.107, L = 282.8, T_start(displayUnit = "degC")) annotation(
          Placement(visible = true, transformation(origin = {84, 128}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.PipeTI s16(D = 0.107, L = 282.8, T_start(displayUnit = "degC") = 353.15) annotation(
          Placement(visible = true, transformation(origin = {78, 156}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.CompositeBlocks.Load C4 annotation(
          Placement(visible = true, transformation(origin = {104, 184}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI s67(D = 0.083, L = 500, T_start(displayUnit = "degC") = 353.15) annotation(
          Placement(visible = true, transformation(origin = {154, 156}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.CompositeBlocks.Load C5 annotation(
          Placement(visible = true, transformation(origin = {254, 184}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI r87(D = 0.07, L = 600, T_start(displayUnit = "degC")) annotation(
          Placement(visible = true, transformation(origin = {234, 128}, extent = {{-10, -10}, {10, 10}}, rotation = 180)));
        SimpleDistricHeating.Components.PipeTI s78(D = 0.07, L = 600, T_start(displayUnit = "degC") = 353.15) annotation(
          Placement(visible = true, transformation(origin = {228, 156}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.PipeTI s47(D = 0.083, L = 282.8, T_start(displayUnit = "degC") = 353.15, allowFlowReversal = true) annotation(
          Placement(visible = true, transformation(origin = {194, 90}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
        SimpleDistricHeating.Components.PipeTI r74(D = 0.083, L = 282.8, T_start(displayUnit = "degC"), allowFlowReversal = true) annotation(
          Placement(visible = true, transformation(origin = {214, 88}, extent = {{-10, -10}, {10, 10}}, rotation = 270)));
        Modelica.Blocks.Interfaces.RealVectorOutput Ts_load[5] annotation(
          Placement(visible = true, transformation(origin = {313, 117}, extent = {{-15, -15}, {15, 15}}, rotation = 0), iconTransformation(origin = {368, 86}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealVectorOutput Tr_load[5] annotation(
          Placement(visible = true, transformation(origin = {314, 64}, extent = {{-16, -16}, {16, 16}}, rotation = 0), iconTransformation(origin = {308, 82}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        Modelica.Blocks.Interfaces.RealVectorOutput mfr_load[5] annotation(
          Placement(visible = true, transformation(origin = {314, 26}, extent = {{-16, -16}, {16, 16}}, rotation = 0), iconTransformation(origin = {312, 32}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
        Modelica.Blocks.Sources.Step T_boil_ref(height = 5, offset = 80, startTime = 40000) annotation(
          Placement(visible = true, transformation(origin = {-224, 102}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        SimpleDistricHeating.Components.Sensors.MassFlowRateSensor mfr47 annotation(
          Placement(visible = true, transformation(origin = {186, 138}, extent = {{-10, -10}, {10, 10}}, rotation = 90)));
        Modelica.Blocks.Sources.Step power(height = -350e3, offset = -50e3, startTime = 80000) annotation(
          Placement(visible = true, transformation(origin = {-44, 108}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
        Modelica.Blocks.Sources.Step power2(height = 350e3, offset = -400e3, startTime = 100000) annotation(
          Placement(visible = true, transformation(origin = {-44, 206}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
      equation
        connect(s01.outlet, s12.inlet) annotation(
          Line(points = {{8, 48}, {60, 48}}, color = {168, 168, 168}));
        connect(r_T_sens.outlet, BOILER.inlet) annotation(
          Line(points = {{-120, 4}, {-203, 4}, {-203, 50}}, color = {168, 168, 168}));
        connect(s_T_sens.outlet, PUMP.inlet) annotation(
          Line(points = {{-138, 48}, {-114, 48}}, color = {168, 168, 168}));
        connect(s_T_sens.T, BOILER.temperatureFeedback) annotation(
          Line(points = {{-138, 58}, {-138, 23}, {-174, 23}}, color = {0, 0, 127}));
        connect(r21.outlet, r10.inlet) annotation(
          Line(points = {{66, 4}, {16, 4}}, color = {168, 168, 168}));
        connect(T_ret, r_T_sens.T) annotation(
          Line(points = {{-133, -7}, {-130, -7}, {-130, -6}, {-120, -6}}, color = {0, 0, 127}));
        connect(T_boiler_out, s_T_sens.T) annotation(
          Line(points = {{-126, 64}, {-138, 64}, {-138, 58}}, color = {0, 0, 127}));
        connect(r_T_sens.outlet, EXP_VESSEL.fluidPort) annotation(
          Line(points = {{-120, 4}, {-240, 4}, {-240, 23}}, color = {168, 168, 168}));
        connect(T_mand.outlet, mfr_mand.inlet) annotation(
          Line(points = {{-62, 48}, {-40, 48}}, color = {168, 168, 168}));
        connect(mfr_mand.outlet, s01.inlet) annotation(
          Line(points = {{-32, 48}, {-8, 48}}, color = {168, 168, 168}));
        connect(T_mand.T, T_supply) annotation(
          Line(points = {{-62, 58}, {-62, 68}, {-52, 68}}, color = {0, 0, 127}));
        connect(mfr_mand.m_flow, mfr_supply) annotation(
          Line(points = {{-32, 58}, {-32, 67}, {-19, 67}}, color = {0, 0, 127}));
        connect(r10.outlet, mfr_rit.inlet) annotation(
          Line(points = {{0, 4}, {-58, 4}}, color = {168, 168, 168}));
        connect(mfr_rit.outlet, r_T_sens.inlet) annotation(
          Line(points = {{-66, 4}, {-112, 4}}, color = {168, 168, 168}));
        connect(mfr_rit.m_flow, mfr_ret) annotation(
          Line(points = {{-66, -6}, {-74, -6}, {-74, -7}, {-79, -7}}, color = {0, 0, 127}));
        connect(s23.outlet, s34.inlet) annotation(
          Line(points = {{126, 48}, {168, 48}}, color = {168, 168, 168}));
        connect(C2.outlet, r32.inlet) annotation(
          Line(points = {{156, 84}, {156, 4}, {134, 4}}, color = {168, 168, 168}));
        connect(r43.outlet, r32.inlet) annotation(
          Line(points = {{174, 4}, {134, 4}}, color = {168, 168, 168}));
        connect(s12.outlet, s23.inlet) annotation(
          Line(points = {{76, 48}, {110, 48}}, color = {168, 168, 168}));
        connect(s45.outlet, C3.inlet) annotation(
          Line(points = {{246, 48}, {248, 48}, {248, 84}}, color = {168, 168, 168}));
        connect(C3.outlet, r54.inlet) annotation(
          Line(points = {{268, 84}, {268, 4}, {254, 4}}, color = {168, 168, 168}));
        connect(s34.outlet, s45.inlet) annotation(
          Line(points = {{184, 48}, {230, 48}}, color = {168, 168, 168}));
        connect(r54.outlet, r43.inlet) annotation(
          Line(points = {{238, 4}, {190, 4}}, color = {168, 168, 168}));
        connect(C4.outlet, r61.inlet) annotation(
          Line(points = {{114, 184}, {114, 128}, {92, 128}}, color = {168, 168, 168}));
        connect(s16.outlet, C4.inlet) annotation(
          Line(points = {{86, 156}, {94, 156}, {94, 184}}, color = {168, 168, 168}));
        connect(s16.outlet, s67.inlet) annotation(
          Line(points = {{86, 156}, {146, 156}}, color = {168, 168, 168}));
        connect(r76.outlet, r61.inlet) annotation(
          Line(points = {{154, 128}, {92, 128}}, color = {168, 168, 168}));
        connect(C5.outlet, r87.inlet) annotation(
          Line(points = {{264, 184}, {264, 128}, {242, 128}}, color = {168, 168, 168}));
        connect(s78.outlet, C5.inlet) annotation(
          Line(points = {{236, 156}, {244, 156}, {244, 184}}, color = {168, 168, 168}));
        connect(s67.outlet, s78.inlet) annotation(
          Line(points = {{162, 156}, {220, 156}}, color = {168, 168, 168}));
        connect(r87.outlet, r76.inlet) annotation(
          Line(points = {{226, 128}, {170, 128}}, color = {168, 168, 168}));
        connect(s01.outlet, s16.inlet) annotation(
          Line(points = {{8, 48}, {8, 156}, {70, 156}}, color = {168, 168, 168}));
        connect(s34.outlet, s34.outlet) annotation(
          Line(points = {{184, 48}, {184, 48}}, color = {168, 168, 168}));
        connect(s34.outlet, s47.inlet) annotation(
          Line(points = {{184, 48}, {194, 48}, {194, 82}}, color = {168, 168, 168}));
        connect(r61.outlet, r10.inlet) annotation(
          Line(points = {{76, 128}, {38, 128}, {38, 4}, {16, 4}}, color = {168, 168, 168}));
        connect(s12.outlet, C1.inlet) annotation(
          Line(points = {{76, 48}, {76, 84}}, color = {168, 168, 168}));
        connect(C1.outlet, r21.inlet) annotation(
          Line(points = {{96, 84}, {96, 4}, {82, 4}}, color = {168, 168, 168}));
        connect(s23.outlet, C2.inlet) annotation(
          Line(points = {{126, 48}, {136, 48}, {136, 84}}, color = {168, 168, 168}));
        connect(r87.outlet, r74.inlet) annotation(
          Line(points = {{226, 128}, {214, 128}, {214, 96}}, color = {168, 168, 168}));
        connect(PUMP.outlet, T_mand.inlet) annotation(
          Line(points = {{-88, 48}, {-70, 48}}, color = {168, 168, 168}));
        connect(BOILER.outlet, s_T_sens.inlet) annotation(
          Line(points = {{-172, 48}, {-146, 48}}, color = {168, 168, 168}));
        connect(C1.Ts_l, Ts_load[1]) annotation(
          Line(points = {{98, 90}, {98, 118}, {313, 118}, {313, 117}}, color = {0, 0, 127}));
        connect(C2.Ts_l, Ts_load[2]) annotation(
          Line(points = {{158, 90}, {158, 118}, {313, 118}, {313, 117}}, color = {0, 0, 127}));
        connect(C3.Ts_l, Ts_load[3]) annotation(
          Line(points = {{270, 90}, {270, 118}, {313, 118}, {313, 117}}, color = {0, 0, 127}));
        connect(C4.Ts_l, Ts_load[4]) annotation(
          Line(points = {{116, 190}, {116, 236}, {314, 236}, {314, 118}}, color = {0, 0, 127}));
        connect(C5.Ts_l, Ts_load[5]) annotation(
          Line(points = {{266, 190}, {266, 236}, {314, 236}, {314, 118}}, color = {0, 0, 127}));
        connect(C1.Tr_l, Tr_load[1]) annotation(
          Line(points = {{98, 78}, {100, 78}, {100, 64}, {314, 64}}, color = {0, 0, 127}));
        connect(C2.Tr_l, Tr_load[2]) annotation(
          Line(points = {{158, 78}, {160, 78}, {160, 64}, {314, 64}}, color = {0, 0, 127}));
        connect(C3.Tr_l, Tr_load[3]) annotation(
          Line(points = {{270, 78}, {272, 78}, {272, 64}, {314, 64}}, color = {0, 0, 127}));
        connect(C4.Tr_l, Tr_load[4]) annotation(
          Line(points = {{116, 178}, {118, 178}, {118, 64}, {314, 64}}, color = {0, 0, 127}));
        connect(C5.Tr_l, Tr_load[5]) annotation(
          Line(points = {{266, 178}, {278, 178}, {278, 64}, {314, 64}}, color = {0, 0, 127}));
        connect(C1.mfr_l, mfr_load[1]) annotation(
          Line(points = {{86, 72}, {86, 26}, {314, 26}}, color = {0, 0, 127}));
        connect(C2.mfr_l, mfr_load[2]) annotation(
          Line(points = {{146, 72}, {146, 26}, {314, 26}}, color = {0, 0, 127}));
        connect(C3.mfr_l, mfr_load[3]) annotation(
          Line(points = {{258, 72}, {258, 26}, {314, 26}}, color = {0, 0, 127}));
        connect(C4.mfr_l, mfr_load[4]) annotation(
          Line(points = {{104, 172}, {104, 26}, {314, 26}}, color = {0, 0, 127}));
        connect(C5.mfr_l, mfr_load[5]) annotation(
          Line(points = {{254, 172}, {278, 172}, {278, 26}, {314, 26}}, color = {0, 0, 127}));
        connect(T_boil_ref.y, BOILER.TemperatureReference) annotation(
          Line(points = {{-212, 102}, {-196, 102}, {-196, 56}}, color = {0, 0, 127}));
        connect(s47.outlet, mfr47.inlet) annotation(
          Line(points = {{194, 98}, {194, 134}}, color = {168, 168, 168}));
        connect(mfr47.outlet, s78.inlet) annotation(
          Line(points = {{194, 142}, {194, 156}, {220, 156}}, color = {168, 168, 168}));
        connect(r74.outlet, r43.inlet) annotation(
          Line(points = {{214, 80}, {214, 4}, {190, 4}}, color = {168, 168, 168}));
        connect(r32.outlet, r21.inlet) annotation(
          Line(points = {{118, 4}, {82, 4}}, color = {168, 168, 168}));
        connect(power.y, C1.loadConsumptionRef) annotation(
          Line(points = {{-33, 108}, {86, 108}, {86, 94}}, color = {0, 0, 127}));
        connect(power.y, C2.loadConsumptionRef) annotation(
          Line(points = {{-32, 108}, {146, 108}, {146, 94}}, color = {0, 0, 127}));
        connect(power.y, C3.loadConsumptionRef) annotation(
          Line(points = {{-32, 108}, {258, 108}, {258, 94}}, color = {0, 0, 127}));
        connect(P_boiler_out, BOILER.P_boiler) annotation(
          Line(points = {{-170, 66}, {-182, 66}, {-182, 54}}, color = {0, 0, 127}));
        connect(power2.y, C4.loadConsumptionRef) annotation(
          Line(points = {{-32, 206}, {104, 206}, {104, 194}}, color = {0, 0, 127}));
        connect(power2.y, C5.loadConsumptionRef) annotation(
          Line(points = {{-32, 206}, {254, 206}, {254, 194}}, color = {0, 0, 127}));
        annotation(
          Diagram(coordinateSystem(extent = {{-500, -500}, {500, 500}})),
          Icon(coordinateSystem(extent = {{-500, -500}, {500, 500}})));
      end Aroma_mod;
    end MultiLoad;
  end Examples;

  package Media
    extends Modelica.Icons.Package;
    constant Modelica.Units.SI.Density rho0 = 985 "Reference constant density";
    constant Modelica.Units.SI.SpecificHeatCapacity cp = 4185 "Reference cp";

    model AccurateValues "Computes accurate values of water properties for reference"
      package Water = Modelica.Media.Water.StandardWater;
      Water.AbsolutePressure p = 5e5;
      Water.Temperature T = 273.15 + 30 + time*(90 - 30);
      Water.ThermodynamicState state = Water.setState_pT(p, T);
      Water.Density rho = Water.density(state);
      Modelica.Units.SI.SpecificHeatCapacity cp = Water.specificHeatCapacityCp(state);
    end AccurateValues;
  end Media;

  package UtilityFunctions
    extends Modelica.Icons.Package;
  end UtilityFunctions;
  annotation(
    uses(Modelica(version = "4.0.0")));
end SimpleDistricHeating;
