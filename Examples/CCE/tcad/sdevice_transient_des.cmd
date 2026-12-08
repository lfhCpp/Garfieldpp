File {
  	Grid    = "../meshes/2D_P5_MIP0_msh.tdr"
	Parameter= "sdevice.par"
	Plot=   "@tdrdat@"
	Current="@plot@"
	Output= "@log@"
}

Electrode {
	{Name="IMP1_electrode"	Voltage=0.0 Material = "Aluminum"}
	{Name="IMP2_electrode" Voltage= 0.0 Material = "Aluminum"}
	{Name="IMP3_electrode" Voltage=0.0 Material = "Aluminum"}
	{Name="IMP4_electrode"	Voltage=0.0 Material = "Aluminum"}
	{Name="IMP5_electrode"	Voltage=0.0 Material = "Aluminum"}
	{Name="BOT_electrode"	Voltage=0.0 Material = "Aluminum"}
}

Physics	{
	Fermi
	Temperature = @temp@
	Mobility(
	 	eHighFieldSaturation
	 	hHighFieldSaturation
	 	PhuMob( Phosphorus Klaassen )
	 )
	Recombination(
			SRH(
				DopingDependence 		
				TempDependence		
				ElectricField(Lifetime=Hurkx DensityCorrection=none)
			)
			#if "@withAvalanche@" == "true"
	 		eAvalanche (vanOverstraeten Eparallel)
			hAvalanche (vanOverstraeten Eparallel)  
			#endif
		)	
	EffectiveIntrinsicDensity(BandGapNarrowing(Slotboom))
	HeavyIon (
		Direction=(0.000000,200.000000)
		Location=(137.5,0.000000)
		Time=0.02e-9
		Length = 200.000000
		wt_hi = 1.0
		LET_f = 1.282E-5
		Picocoulomb
		Gaussian 
		)

}

Physics(MaterialInterface="Oxide/Silicon") {
		Charge(Conc = 1e12 ) 					
}

#if @fluence@ != 0
Physics (material = "Silicon"){
	Traps(
		(Acceptor Level
		fromCondBand
		Conc = @<A1_eta*fluence>@
		EnergyMid = 0.525
		eXsection = @A1_ex@ 
		hXsection = @A1_hx@)

		(Acceptor Level
		fromValBand
		Conc = @<A2_eta*fluence>@
		EnergyMid = 0.90
		eXsection = @A2_ex@ 
		hXsection = @A2_hx@)

		(Donor Level
		fromValBand
		Conc = @<D1_eta*fluence>@
		EnergyMid = 0.48
		eXsection = @D1_ex@ 
		hXsection = @D1_hx@)
	)
}
#endif

Plot {
	eDensity hDensity eCurrent/Vector hCurrent/Vector Potential
	SpaceCharge ElectricField/Vector Doping eMobility hMobility
	SRHRecombination HeavyIonChargeDensity AvalancheGeneration eAlphaAvalanche hAlphaAvalanche
	eAvalanche hAvalanche eTrappedCharge hTrappedCharge eGapStatesRecombination hGapStatesRecombination
	eDiffusivityMobility hDiffusivityMobility eLifetime hLifetime ConductionCurrentDensity DisplacementCurrentDensity
	eDriftVelocity/Vector eVelocity/Vector eSaturationVelocity 
	hDriftVelocity/Vector hVelocity/Vector hSaturationVelocity
}

Math{
	Method = blocked
	SubMethod = pardiso
	NumberOfThreads = maximum
	Digits=5
	Extrapolate
	RelErrControl
	Derivatives
	Notdamped = 50
	Iterations = 15

 	RecBoxIntegr(5e-3 50 5000)
	CheckTransientError
	TransientDigits = 5
}

Solve {
	Coupled(iterations = 600){Poisson}
	Coupled{Poisson Hole Electron}
	Quasistationary(
		InitialStep=1e-3
		Maxstep=0.04
		MinStep=1e-7
		Increment=1.4
		Decrement=2
		Goal{ name="BOT_electrode" voltage= @voltage@}
	){ 
		Coupled {Poisson Electron Hole}
	}
	NewCurrentPrefix = "transient"
	Transient( 
		InitialTime = 0.0 
		FinalTime=20.0e-9
		InitialStep=0.5E-11
		MaxStep=2E-9
	){
		Coupled (iterations=8, notdamped=15) { Poisson Electron Hole } 
	}
}
