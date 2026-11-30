module TimeStepperAccuracy

include("setup.jl")

using moment_kinetics.load_data: get_run_info_no_setup, close_run_info, get_variable

using moment_kinetics.StatsBase: mean

sound_wave = OptionsDict("composition" => OptionsDict("n_ion_species" => 1,
                                                      "n_neutral_species" => 1,
                                                      "electron_physics" => "boltzmann_electron_response",
                                                      "T_e" => 1.0),
                         "ion_species_1" => OptionsDict("initial_density" => 0.5,
                                                        "initial_temperature" => 0.3333333333333333),
                         "z_IC_ion_species_1" => OptionsDict("initialization_option" => "sinusoid",
                                                             "density_amplitude" => 0.5,
                                                             "density_phase" => 0.0,
                                                             "upar_amplitude" => 0.4,
                                                             "upar_phase" => 1.0,
                                                             "temperature_amplitude" => 0.1,
                                                             "temperature_phase" => 3.0),
                         "neutral_species_1" => OptionsDict("initial_density" => 0.5,
                                                            "initial_temperature" => 0.3333333333333333),
                         "z_IC_neutral_species_1" => OptionsDict("initialization_option" => "sinusoid",
                                                                 "density_amplitude" => 0.5,
                                                                 "density_phase" => 3.0,
                                                                 "upar_amplitude" => 0.4,
                                                                 "upar_phase" => 4.0,
                                                                 "temperature_amplitude" => 0.1,
                                                                 "temperature_phase" => 5.0),
                         "output" => OptionsDict("run_name" => "sound_wave",),
                         "evolve_moments" => OptionsDict("density" => false,
                                                         "parallel_flow" => false,
                                                         "pressure" => false),
                         "reactions" => OptionsDict("charge_exchange_frequency" => 0.8885765876316732,
                                                    "ionization_frequency" => 0.0),
                         "timestepping" => OptionsDict("nstep" => 10,
                                                       "dt" => 1.0e-3,
                                                       "nwrite" => 10,
                                                       "nwrite_dfns" => 10,
                                                       "split_operators" => false),
                         "r" => OptionsDict("ngrid" => 1,
                                            "nelement" => 1,
                                            "discretization" => "chebyshev_pseudospectral"),
                         "vperp" => OptionsDict("ngrid" => 1,
                                                "nelement" => 1,
                                                "L" => 1.4142135623730951,
                                                "discretization" => "chebyshev_pseudospectral"),
                         "z" => OptionsDict("discretization" => "chebyshev_pseudospectral",
                                            "ngrid" => 9,
                                            "nelement" => 2,
                                             "bc" => "periodic",
                                           ),
                         "vpa" => OptionsDict("discretization" => "chebyshev_pseudospectral",
                                              "ngrid" => 17,
                                              "nelement" => 8,
                                              "L" => 11.313708498984761,
                                             "bc" => "zero",
                                             ),
                         "vz" => OptionsDict("discretization" => "chebyshev_pseudospectral",
                                             "ngrid" => 17,
                                             "nelement" => 8,
                                             "L" => 11.313708498984761,
                                             "bc" => "zero",
                                            ),
                        )

sound_wave_split1 =
    recursive_merge(sound_wave,
                    OptionsDict("output" => OptionsDict("run_name" => "sound_wave_split1"),
                                "evolve_moments" => OptionsDict("density" => true)))

sound_wave_split2 =
    recursive_merge(sound_wave_split1,
                    OptionsDict("output" => OptionsDict("run_name" => "sound_wave_split2"),
                                "evolve_moments" => OptionsDict("parallel_flow" => true)))

sound_wave_split3 =
    recursive_merge(sound_wave_split2,
                    OptionsDict("output" => OptionsDict("run_name" => "sound_wave_split3"),
                                "evolve_moments" => OptionsDict("pressure" => true),
                                "vpa" => OptionsDict("L" => 13.856406460551018),
                                "vz" => OptionsDict("L" => 13.856406460551018)))

wall_bc = OptionsDict("composition" => OptionsDict("n_ion_species" => 1,
                                                   "n_neutral_species" => 0,
                                                   "electron_physics" => "boltzmann_electron_response",
                                                   "T_e" => 0.2,
                                                   "T_wall" => 0.1),
                      "krook_collisions" => OptionsDict("use_krook" => true),
                      "ion_species_1" => OptionsDict("initial_density" => 1.0,
                                                     "initial_temperature" => 0.3333333333333333),
                      "z_IC_ion_species_1" => OptionsDict("initialization_option" => "gaussian",
                                                          "density_amplitude" => 0.0,
                                                          "density_phase" => 0.0,
                                                          "upar_amplitude" => 1.4142135623730951,
                                                          "upar_phase" => 0.0,
                                                          "temperature_amplitude" => 0.0,
                                                          "temperature_phase" => 0.0),
                      "vpa_IC_ion_species_1" => OptionsDict("initialization_option" => "gaussian",
                                                            "density_amplitude" => 1.0,
                                                            "density_phase" => 0.0,
                                                            "upar_amplitude" => 0.0,
                                                            "upar_phase" => 0.0,
                                                            "temperature_amplitude" => 0.0,
                                                            "temperature_phase" => 0.0),
                      "output" => OptionsDict("run_name" => "wall_bc"),
                      "evolve_moments" => OptionsDict("density" => false,
                                                      "parallel_flow" => false,
                                                      "pressure" => false),
                      "timestepping" => OptionsDict("nstep" => 10,
                                                    "dt" => 4.0e-4,
                                                    "nwrite" => 1500,
                                                    "split_operators" => false),
                      "r" => OptionsDict("ngrid" => 1,
                                         "nelement" => 1),
                      "z" => OptionsDict("ngrid" => 5,
                                         "nelement" => 16,
                                         "bc" => "wall",
                                         "discretization" => "chebyshev_pseudospectral"),
                      "vpa" => OptionsDict("ngrid" => 5,
                                           "nelement" => 63,
                                           "L" => 20.0,
                                           "bc" => "zero",
                                           "discretization" => "chebyshev_pseudospectral",
                                           "element_spacing_option" => "coarse_tails4"),
                      "ion_source_1" => OptionsDict("active" => true,
                                                    "z_profile" => "gaussian",
                                                    "z_width" => 0.125,
                                                    "source_strength" => 20.0,
                                                    "source_T" => 2.0),
                     )

wall_bc_split1 = recursive_merge(wall_bc,
                                 OptionsDict("output" => OptionsDict("run_name" => "wall_bc_split1"),
                                             "evolve_moments" => OptionsDict("density" => true)))
wall_bc_split2 = recursive_merge(wall_bc_split1,
                                 OptionsDict("output" => OptionsDict("run_name" => "wall_bc_split2"),
                                             "vpa" => OptionsDict("L" => 16.0,
                                                                  "element_spacing_option" => "coarse_tails3"),
                                             "evolve_moments" => OptionsDict("parallel_flow" => true)))
wall_bc_split3 = recursive_merge(wall_bc_split2,
                                 OptionsDict("output" => OptionsDict("run_name" => "wall_bc_split3"),
                                             "vpa" => OptionsDict("L" => 20.0,
                                                                  "element_spacing_option" => "coarse_tails4"),
                                             "evolve_moments" => OptionsDict("pressure" => true),
                                             "ion_numerical_dissipation" => OptionsDict("force_minimum_pdf_value" => 0.0),
                                            ))

wall_bc_setup = recursive_merge(wall_bc,
                                OptionsDict("timestepping" => OptionsDict("nstep" => wall_bc["timestepping"]["nwrite"])))
wall_bc_split1_setup = recursive_merge(wall_bc_split1,
                                       OptionsDict("timestepping" => OptionsDict("nstep" => wall_bc["timestepping"]["nwrite"])))
wall_bc_split2_setup = recursive_merge(wall_bc_split2,
                                       OptionsDict("timestepping" => OptionsDict("nstep" => wall_bc["timestepping"]["nwrite"])))
wall_bc_split3_setup = recursive_merge(wall_bc_split3,
                                       OptionsDict("timestepping" => OptionsDict("nstep" => wall_bc["timestepping"]["nwrite"])))

flat = OptionsDict("composition" => OptionsDict("n_ion_species" => 1,
                                                   "n_neutral_species" => 0,
                                                   "electron_physics" => "boltzmann_electron_response",
                                                   "T_e" => 0.2,
                                                   "T_wall" => 0.1),
                      "krook_collisions" => OptionsDict("use_krook" => true),
                      "ion_species_1" => OptionsDict("initial_density" => 1.0,
                                                     "initial_temperature" => 0.3333333333333333),
                      "z_IC_ion_species_1" => OptionsDict("initialization_option" => "gaussian",
                                                          "density_amplitude" => 0.0,
                                                          "density_phase" => 0.0,
                                                          "upar_amplitude" => 1.4142135623730951,
                                                          "upar_phase" => 0.0,
                                                          "temperature_amplitude" => 0.0,
                                                          "temperature_phase" => 0.0),
                      "vpa_IC_ion_species_1" => OptionsDict("initialization_option" => "gaussian",
                                                            "density_amplitude" => 1.0,
                                                            "density_phase" => 0.0,
                                                            "upar_amplitude" => 0.0,
                                                            "upar_phase" => 0.0,
                                                            "temperature_amplitude" => 0.0,
                                                            "temperature_phase" => 0.0),
                      "output" => OptionsDict("run_name" => "flat"),
                      "evolve_moments" => OptionsDict("density" => false,
                                                      "parallel_flow" => false,
                                                      "pressure" => false),
                      "timestepping" => OptionsDict("nstep" => 10,
                                                    "dt" => 1.0e-4,
                                                    "nwrite" => 30000,
                                                    "split_operators" => false),
                      "r" => OptionsDict("ngrid" => 1,
                                         "nelement" => 1),
                      "z" => OptionsDict("ngrid" => 5,
                                         "nelement" => 16,
                                         "bc" => "wall",
                                         "discretization" => "chebyshev_pseudospectral"),
                      "vpa" => OptionsDict("ngrid" => 5,
                                           "nelement" => 63,
                                           "L" => 20.0,
                                           "bc" => "zero",
                                           "discretization" => "chebyshev_pseudospectral",
                                           "element_spacing_option" => "coarse_tails4"),
                      "ion_source_1" => OptionsDict("active" => true,
                                                    "z_profile" => "constant",
                                                    "source_strength" => 3.0,
                                                    "source_T" => 2.0),
                     )

flat_split1 = recursive_merge(flat,
                                 OptionsDict("output" => OptionsDict("run_name" => "flat_split1"),
                                             "evolve_moments" => OptionsDict("density" => true)))
flat_split2 = recursive_merge(flat_split1,
                                 OptionsDict("output" => OptionsDict("run_name" => "flat_split2"),
                                             "evolve_moments" => OptionsDict("parallel_flow" => true)))
flat_split3 = recursive_merge(flat_split2,
                                 OptionsDict("output" => OptionsDict("run_name" => "flat_split3"),
                                             #"z" => OptionsDict("ngrid" => 5,
                                             #                   "nelement" => 32),
                                             #"vpa" => OptionsDict("nelement" => 15,
                                             #                     "element_spacing_option" => "coarse_tails8.660254037844386"),
                                             "evolve_moments" => OptionsDict("pressure" => true),
                                             #"timestepping" => OptionsDict("dt" => 2.0e-3),
                                             "ion_numerical_dissipation" => OptionsDict("force_minimum_pdf_value" => 0.0),
                                            ))

flat_setup = recursive_merge(flat,
                                OptionsDict("timestepping" => OptionsDict("nstep" => flat["timestepping"]["nwrite"]),
                                            "ion_source_1" => OptionsDict("source_strength" => 20.0)),
                               )
flat_split1_setup = recursive_merge(flat_split1,
                                OptionsDict("timestepping" => OptionsDict("nstep" => flat["timestepping"]["nwrite"]),
                                            "ion_source_1" => OptionsDict("source_strength" => 20.0)),
                                      )
flat_split2_setup = recursive_merge(flat_split2,
                                OptionsDict("timestepping" => OptionsDict("nstep" => flat["timestepping"]["nwrite"]),
                                            "ion_source_1" => OptionsDict("source_strength" => 20.0)),
                                      )
flat_split3_setup = recursive_merge(flat_split3,
                                OptionsDict("timestepping" => OptionsDict("nstep" => flat["timestepping"]["nwrite"]),
                                            "ion_source_1" => OptionsDict("source_strength" => 100.0,
                                                                          "source_T" => 4.0)),
                                      )

recycling = OptionsDict("composition" => OptionsDict("n_ion_species" => 1,
                                                     "n_neutral_species" => 1,
                                                     "electron_physics" => "boltzmann_electron_response",
                                                     "T_e" => 0.2,
                                                     "T_wall" => 0.1,
                                                     "recycling_fraction" => 0.5),
                        "krook_collisions" => OptionsDict("use_krook" => true),
                        "ion_species_1" => OptionsDict("initial_density" => 1.0,
                                                       "initial_temperature" => 0.3333333333333333),
                        "z_IC_ion_species_1" => OptionsDict("initialization_option" => "gaussian",
                                                            "density_amplitude" => 0.0,
                                                            "density_phase" => 0.0,
                                                            "upar_amplitude" => 1.4142135623730951,
                                                            "upar_phase" => 0.0,
                                                            "temperature_amplitude" => 0.0,
                                                            "temperature_phase" => 0.0),
                        "vpa_IC_ion_species_1" => OptionsDict("initialization_option" => "gaussian",
                                                              "density_amplitude" => 1.0,
                                                              "density_phase" => 0.0,
                                                              "upar_amplitude" => 0.0,
                                                              "upar_phase" => 0.0,
                                                              "temperature_amplitude" => 0.0,
                                                              "temperature_phase" => 0.0),
                        "neutral_species_1" => OptionsDict("initial_density" => 1.0,
                                                           "initial_temperature" => 0.3333333333333333),
                        "z_IC_neutral_species_1" => OptionsDict("initialization_option" => "gaussian",
                                                                "density_amplitude" => 0.001,
                                                                "density_phase" => 0.0,
                                                                "upar_amplitude" => 1.4142135623730951,
                                                                "upar_phase" => 0.0,
                                                                "temperature_amplitude" => 0.0,
                                                                "temperature_phase" => 0.0),
                        "vz_IC_neutral_species_1" => OptionsDict("initialization_option" => "gaussian",
                                                                 "density_amplitude" => 1.0,
                                                                 "density_phase" => 0.0,
                                                                 "upar_amplitude" => 0.0,
                                                                 "upar_phase" => 0.0,
                                                                 "temperature_amplitude" => 0.0,
                                                                 "temperature_phase" => 0.0),
                        "output" => OptionsDict("run_name" => "recycling"),
                        "evolve_moments" => OptionsDict("density" => false,
                                                        "parallel_flow" => false,
                                                        "pressure" => false),
                        "reactions" => OptionsDict("charge_exchange_frequency" => 1.0606601717798214,
                                                   "ionization_frequency" => 0.7071067811865476),
                        "timestepping" => OptionsDict("nstep" => 10,
                                                      "dt" => 4.0e-3,
                                                      "nwrite" => 200,
                                                      "split_operators" => false),
                        "r" => OptionsDict("ngrid" => 1,
                                           "nelement" => 1),
                        "z" => OptionsDict("ngrid" => 9,
                                           "nelement" => 8,
                                           "bc" => "wall",
                                           "discretization" => "chebyshev_pseudospectral"),
                        "vpa" => OptionsDict("ngrid" => 10,
                                             "nelement" => 15,
                                             "L" => 25.455844122715714,
                                             "bc" => "zero",
                                             "discretization" => "chebyshev_pseudospectral",
                                             "element_spacing_option" => "coarse_tails7.0710678118654755"),
                        "vz" => OptionsDict("ngrid" => 10,
                                            "nelement" => 15,
                                            "L" => 25.455844122715714,
                                            "bc" => "zero",
                                            "discretization" => "chebyshev_pseudospectral",
                                            "element_spacing_option" => "coarse_tails7.0710678118654755"),
                        "ion_source_1" => OptionsDict("active" => true,
                                                      "z_profile" => "gaussian",
                                                      "z_width" => 0.125,
                                                      "source_strength" => 2.0,
                                                      "source_T" => 2.0),
                       )

recycling_split1 = recursive_merge(recycling,
                                   OptionsDict("output" => OptionsDict("run_name" => "recycling_split1"),
                                               "evolve_moments" => OptionsDict("density" => true)))
recycling_split2 = recursive_merge(recycling_split1,
                                   OptionsDict("output" => OptionsDict("run_name" => "recycling_split2"),
                                               "evolve_moments" => OptionsDict("parallel_flow" => true)))
recycling_split3 = recursive_merge(recycling_split2,
                                   OptionsDict("output" => OptionsDict("run_name" => "recycling_split3"),
                                               "z" => OptionsDict("ngrid" => 5,
                                                                  "nelement" => 32),
                                               "vpa" => OptionsDict("nelement" => 31,
                                                                    "L" => 31.17691453623979,
                                                                    "element_spacing_option" => "coarse_tails8.660254037844386"),
                                               "vz" => OptionsDict("nelement" => 31,
                                                                   "L" => 31.17691453623979,
                                                                   "element_spacing_option" => "coarse_tails8.660254037844386"),
                                               "evolve_moments" => OptionsDict("pressure" => true),
                                               "ion_numerical_dissipation" => OptionsDict("force_minimum_pdf_value" => 0.0),
                                               "neutral_numerical_dissipation" => OptionsDict("force_minimum_pdf_value" => 0.0)
                                              ))

recycling_setup = recursive_merge(recycling,
                                  OptionsDict("timestepping" => OptionsDict("nstep" => 100)))
recycling_split1_setup = recursive_merge(recycling_split1,
                                         OptionsDict("timestepping" => OptionsDict("nstep" => 100)))
recycling_split2_setup = recursive_merge(recycling_split2,
                                         OptionsDict("timestepping" => OptionsDict("nstep" => 100)))
recycling_split3_setup = recursive_merge(recycling_split3,
                                         OptionsDict("timestepping" => OptionsDict("nstep" => 100)))

# We might want to test the timestep accuracy from a restarted run, to avoid an initial
# transient that might be badly behaved due to initial conditions that are not perfectly
# smooth, etc. In this case the input file for the 'setup run' can be passed as the first
# argument. For kinetic electron runs, we might want a first Boltzmann electron run
# (`setup_input1`), followed by a kinetic electron run to restart from (`setup_input2`).
function get_accuracy(input_dict, restart=false)
    input_dict = deepcopy(input_dict)
    test_output_directory = input_dict["output"]["base_directory"]
    run_name = input_dict["output"]["run_name"]

    output_dirs = String[]
    for i ∈ 1:2
        this_run_name = run_name * "$i"
        push!(output_dirs, joinpath(test_output_directory, this_run_name))
        input_dict["output"]["run_name"] = this_run_name

        quietoutput() do
            run_moment_kinetics(input_dict; restart)
        end

        input_dict["timestepping"]["dt"] /= 2.0
        input_dict["timestepping"]["nstep"] *= 2
        input_dict["timestepping"]["nwrite"] *= 2
        input_dict["timestepping"]["nwrite_dfns"] *= 2
    end

    this_run_name = run_name * "final"
    # Decrease again so 'final' run has 4x smaller timestep than the last 'test' run.
    input_dict["timestepping"]["dt"] /= 2.0
    input_dict["timestepping"]["nstep"] *= 2
    input_dict["timestepping"]["nwrite"] *= 2
    input_dict["timestepping"]["nwrite_dfns"] *= 2
    push!(output_dirs, joinpath(test_output_directory, this_run_name))
    input_dict["output"]["run_name"] = this_run_name

    quietoutput() do
        run_moment_kinetics(input_dict; restart)
    end

    if global_rank[] == 0
        run_info = get_run_info_no_setup(output_dirs...)
        phi = get_variable(run_info, "phi")
        close_run_info(run_info)

        final_phi = phi[end][:,:,end]
        errors = [p[:,:,end] .- final_phi for p ∈ phi[1:end-1]]

        error_rms = [sqrt(mean(err.^2)) for err ∈ errors]
        error_max = [maximum(abs.(err)) for err ∈ errors]

        ratios_rms = [error_rms[i] / error_rms[i+1] for i ∈ 1:length(error_rms)-1]
        ratios_max = [error_max[i] / error_max[i+1] for i ∈ 1:length(error_max)-1]

        # Expect the errors to reduce by factors of 2^p at each step, where p is the order
        # of accuracy. Then p=log2(ratio). Take the minimum to be conservative.
        accuracy_order_rms = minimum(log2.(ratios_rms))
        accuracy_order_max = minimum(log2.(ratios_max))
    else
        accuracy_order_rms = nothing
        accuracy_order_max = nothing
    end

    return error_rms, error_max, accuracy_order_rms, accuracy_order_max
end

function test_accuracy(input_dict, setup_input1=nothing, setup_input2=nothing;
                       atol=0.3, imex=false)

    input_dict = deepcopy(input_dict)
    if setup_input1 !== nothing
        setup_input1 = deepcopy(setup_input1)
    end
    if setup_input2 !== nothing
        setup_input2 = deepcopy(setup_input2)
    end

    test_output_directory = get_MPI_tempdir()

    input_dict["output"]["base_directory"] = test_output_directory

    restart = false
    if setup_input1 !== nothing
        setup_name = "setup1"
        setup_input1["output"]["base_directory"] = test_output_directory
        setup_input1["output"]["run_name"] = setup_name

        quietoutput() do
            run_moment_kinetics(setup_input1)
        end

        restart = joinpath(test_output_directory, setup_name, setup_name * ".dfns.h5")
    end

    if setup_input2 !== nothing
        setup_name = "setup2"
        setup_input2["output"]["base_directory"] = test_output_directory
        setup_input2["output"]["run_name"] = setup_name

        quietoutput() do
            run_moment_kinetics(setup_input2; restart)
        end

        restart = joinpath(test_output_directory, setup_name, setup_name * ".dfns.h5")
    end

    if !imex
        methods = [("SSPRK1", 1),
                   ("SSPRK2", 2),
                   ("SSPRK4", 3),
                   ("Fekete10(4)", 4),
                   ("Fekete4(3)", 3),
                  ]
        @long push!(methods, [("SSPRK3", 3),
                              ("RKF5(4)", 5),
                              ("Fekete6(4)", 4),
                              ("Fekete4(2)", 2),
                             ]...)
    else
        methods = Tuple{String,Int64}[]
    end
    # KennedyCarpenterARK437 is a 4th order IMEX method, and seems to give relatively
    # large minimum errors on some tests - not sure why exactly but skip for now. Could be
    # useful to revisit this if implicit ion shape function advance is implemented that
    # allows taking significantly longer timesteps, that would allow probing whether
    # convergence order is as expected when the error is large enough and whether the
    # issue is related to numerical stability or to rounding error.
    push!(methods, [#("KennedyCarpenterARK437", 4),
                    ("KennedyCarpenterARK324", 3),
                    ("PareschiRusso2(3,3,2)", 2),
                    ("PareschiRusso3(4,3,3)", 3),
                   ]...)
    @long push!(methods, [("PareschiRusso2(2,2,2)", 2),
                          ("PareschiRusso2(3,2,2)", 2),
                          ("EulerIMEX", 1),
                         ]...)

    @testset "$method" for (method, expected_order) ∈ methods
        println("    - $method")
        this_input_dict = deepcopy(input_dict)
        this_input_dict["output"]["run_name"] *= method
        this_input_dict["timestepping"]["type"] = method
        # Need to use fixed timestep size to check order of accuracy.
        this_input_dict["timestepping"]["adaptive"] = false

        error_rms, error_max, accuracy_order_rms, accuracy_order_max =
            get_accuracy(this_input_dict, restart)

        if global_rank[] == 0
            # If the first error is too small probably the errors are being limited by
            # rounding errors, in which case we do not expect to find the errors reducing
            # by the expected order of the method. Empirically, 1e-11 for rms and 2e-11
            # for max seem to be roughly the minimum error in these tests, so first error
            # needs to be at least 2^expected_order times bigger to be able to measure the
            # accuracy order.
            if error_rms[1] > 1.0e-11 * 2.0^expected_order
                @test isapprox(accuracy_order_rms, expected_order; atol)
            end
            if error_max[1] > 2.0e-11 * 2.0^expected_order
                @test isapprox(accuracy_order_max, expected_order; atol)
            end
        end
    end

    if global_rank[] == 0
        # Delete output directory to avoid using too much disk space
        rm(realpath(test_output_directory); recursive=true)
    end
    return nothing
end

function runtests()
    @testset "timestepper accuracy" verbose = use_verbose begin
        @testset "$(input_dict["output"]["run_name"])" verbose = use_verbose for (input_dict, setup_input1, setup_input2, imex) ∈ [(sound_wave, nothing, nothing, false),
                                                                                                                                   (sound_wave_split1, nothing, nothing, false),
                                                                                                                                   (sound_wave_split2, nothing, nothing, false),
                                                                                                                                   (sound_wave_split3, nothing, nothing, false),
                                                                                                                                   (wall_bc, wall_bc_setup, nothing, false),
                                                                                                                                   (wall_bc_split1, wall_bc_split1_setup, nothing, false),
                                                                                                                                   (wall_bc_split2, wall_bc_split2_setup, nothing, false),
                                                                                                                                   (wall_bc_split3, wall_bc_split3_setup, nothing, false),
                                                                                                                                   (flat, flat_setup, nothing, false),
                                                                                                                                   (flat_split1, flat_split1_setup, nothing, false),
                                                                                                                                   (flat_split2, flat_split2_setup, nothing, false),
                                                                                                                                   (flat_split3, flat_split3_setup, nothing, false),
                                                                                                                                   (recycling, recycling_setup, nothing, false),
                                                                                                                                   (recycling_split1, recycling_split1_setup, nothing, false),
                                                                                                                                   (recycling_split2, recycling_split2_setup, nothing, false),
                                                                                                                                   (recycling_split3, recycling_split3_setup, nothing, false),
                                                                                                                                  ]
            println("  - $(input_dict["output"]["run_name"])")
            test_accuracy(input_dict, setup_input1, setup_input2; imex)
        end
    end
    return nothing
end

end # TimeStepperAccuracy

using .TimeStepperAccuracy
TimeStepperAccuracy.runtests()
