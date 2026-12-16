File {
   Grid="simplemos.grd" Parameter="models.par"
   Plot=   "simplemos.tdr"
   Current="simplemos.plt"
   Output= "simplemos.log"
}

Electrode {
   { Name="source"    Voltage= 0.0 }
   { Name="drain"     Voltage= 0.0 }
   { Name="gate"      Voltage= 0.0 Barrier=0 }
   { Name="substrate" Voltage= 0.0 }
}

Physics{
   EffectiveIntrinsicDensity( OldSlotboom )
}

Physics(Material="Silicon"){
   Mobility(
      PhuMob
      HighFieldSaturation
      Enormal
   )
   Recombination(
      SRH( DopingDependence )
   )
}

Math {
   Extrapolate
   Iterations= 40
   ExitOnFailure
}

Solve {
   Coupled(Iterations= 100){ Poisson }
   Coupled {Poisson Electron Hole}

   Quasistationary(
      InitialStep= 0.1 Increment= 1.5
      MinStep= 1e-5 MaxStep= 1
      Goal { Name="drain" Voltage=0.05 }
   ){ Coupled {Poisson Electron Hole} }

   NewCurrentPrefix="IdVg_"
   Quasistationary(
      DoZero
      InitialStep= 0.01 Increment= 1.5
      MinStep= 1e-5 MaxStep= 0.05
      Goal { Name="gate" Voltage= 2.5 }
   ){ Coupled {Poisson Electron Hole} CurrentPlot(Time=(Range=(0 1) Intervals=50)) }
}
