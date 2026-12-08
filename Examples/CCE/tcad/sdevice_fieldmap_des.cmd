File {
	Grid=   "../meshes/2D_P1_msh.tdr"
	Parameter= "sdevice.par"
	Plot=   "@tdrdat@"
	Current="@plot@"
	Output= "@log@"
}

Electrode {
	{Name="IMP1_electrode"	Voltage=0.0 Material = "Aluminum"}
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
}
Physics(MaterialInterface="Oxide/Silicon") {
		Charge(Conc = 1e12 ) 					
}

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
}

Solve {
	Coupled(iterations = 600){Poisson}
	Coupled{Poisson Hole Electron}
	Quasistationary(
		InitialStep=1e-3
		Maxstep=0.04
		MinStep=1e-5
		Increment=1.4
		Decrement=2
		Goal{ name="BOT_electrode" voltage= @voltage@}
	){ 
		Coupled {Poisson Electron Hole}
	}
}


