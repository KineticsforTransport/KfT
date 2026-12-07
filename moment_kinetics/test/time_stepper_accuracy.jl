module TimeStepperAccuracy

include("setup.jl")

using moment_kinetics.input_structs
using moment_kinetics.load_data: get_run_info_no_setup, close_run_info, get_variable
using moment_kinetics.type_definitions

using moment_kinetics.StatsBase: mean
using moment_kinetics.analysis.OrderedCollections
using Test: @test_broken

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
                                                    "dt" => 1.0e-3,
                                                    "nwrite" => 600,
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
                                             "evolve_moments" => OptionsDict("parallel_flow" => true),
                                             "timestepping" => OptionsDict("dt" => 4.0e-4,
                                                                           "nwrite" => 1500)))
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
                                       OptionsDict("timestepping" => OptionsDict("nstep" => wall_bc_split1["timestepping"]["nwrite"])))
wall_bc_split2_setup = recursive_merge(wall_bc_split2,
                                       OptionsDict("timestepping" => OptionsDict("nstep" => wall_bc_split2["timestepping"]["nwrite"])))
wall_bc_split3_setup = recursive_merge(wall_bc_split3,
                                       OptionsDict("timestepping" => OptionsDict("nstep" => wall_bc_split3["timestepping"]["nwrite"])))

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
                                                      "dt" => 1.0e-5,
                                                      "nwrite" => 20000),
                        "r" => OptionsDict("ngrid" => 1,
                                           "nelement" => 1),
                        "z" => OptionsDict("ngrid" => 5,
                                           "nelement" => 32,
                                           "bc" => "wall",
                                           "discretization" => "chebyshev_pseudospectral"),
                        "vpa" => OptionsDict("ngrid" => 6,
                                             "nelement" => 31,
                                             "L" => 25.455844122715714,
                                             "bc" => "zero",
                                             "discretization" => "chebyshev_pseudospectral",
                                             "element_spacing_option" => "coarse_tails7.0710678118654755"),
                        "vz" => OptionsDict("ngrid" => 6,
                                            "nelement" => 31,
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
                                               "evolve_moments" => OptionsDict("density" => true),
                                               "timestepping" => OptionsDict("dt" => 1.0e-5,
                                                                             "nwrite" => 20000),
                                              ))
recycling_split2 = recursive_merge(recycling_split1,
                                   OptionsDict("output" => OptionsDict("run_name" => "recycling_split2"),
                                               "evolve_moments" => OptionsDict("parallel_flow" => true),
                                               "timestepping" => OptionsDict("dt" => 5.0e-6,
                                                                             "nwrite" => 40000),
                                               "ion_numerical_dissipation" => OptionsDict("force_minimum_pdf_value" => 0.0),
                                               "neutral_numerical_dissipation" => OptionsDict("force_minimum_pdf_value" => 0.0)
                                              ))
recycling_split3 = recursive_merge(recycling_split2,
                                   OptionsDict("output" => OptionsDict("run_name" => "recycling_split3"),
                                               "vpa" => OptionsDict("L" => 31.17691453623979,
                                                                    "element_spacing_option" => "coarse_tails8.660254037844386"),
                                               "vz" => OptionsDict("L" => 31.17691453623979,
                                                                   "element_spacing_option" => "coarse_tails8.660254037844386"),
                                               "evolve_moments" => OptionsDict("pressure" => true),
                                               "timestepping" => OptionsDict("dt" => 1.0e-5,
                                                                             "nwrite" => 20000),
                                              ))

recycling_setup = recursive_merge(recycling,
                                  OptionsDict("timestepping" => OptionsDict("nstep" => recycling["timestepping"]["nwrite"])))
recycling_split1_setup = recursive_merge(recycling_split1,
                                         OptionsDict("timestepping" => OptionsDict("nstep" => recycling_split1["timestepping"]["nwrite"])))
recycling_split2_setup = recursive_merge(recycling_split2,
                                         OptionsDict("timestepping" => OptionsDict("nstep" => recycling_split2["timestepping"]["nwrite"])))
recycling_split3_setup = recursive_merge(recycling_split3,
                                         OptionsDict("timestepping" => OptionsDict("nstep" => recycling_split3["timestepping"]["nwrite"])))

kinetic_electron_boltzmann_setup = OptionsDict(
    "output" => OptionsDict("run_name" => "kinetic_electron_boltzmann_setup"),
    "evolve_moments" => OptionsDict("density" => true,
                                    "parallel_flow" => true,
                                    "pressure" => true),
    "r" => OptionsDict("ngrid" => 1,
                       "nelement" => 1),
    "z" => OptionsDict("ngrid" => 5,
                       "discretization" => "gausslegendre_pseudospectral",
                       "nelement" => 8,
                       "bc" => "wall"),
    "vpa" => OptionsDict("ngrid" => 6,
                         "discretization" => "gausslegendre_pseudospectral",
                         "nelement" => 17,
                         "L" => 41.569219381653056,
                         "bc" => "zero",
                         "element_spacing_option" => "coarse_tails8.660254037844386"),
    "composition" => OptionsDict("T_e" => 0.2,
                                 "n_ion_species" => 1,
                                 "n_neutral_species" => 0),
    "ion_species_1" => OptionsDict("initial_temperature" => 0.06666666666666667,
                                   "initial_density" => 1.0),
    "z_IC_ion_species_1" => OptionsDict("initialization_option" => "gaussian",
                                        "density_amplitude" => 1.0,
                                        "temperature_amplitude" => 0.0,
                                        "density_phase" => 0.0,
                                        "upar_amplitude" => 1.4142135623730951,
                                        "temperature_phase" => 0.0,
                                        "upar_phase" => 0.0),
    "vpa_IC_ion_species_1" => OptionsDict("initialization_option" => "gaussian",
                                          "density_amplitude" => 1.0,
                                          "temperature_amplitude" => 0.0,
                                          "density_phase" => 0.0,
                                          "upar_amplitude" => 0.0,
                                          "temperature_phase" => 0.0,
                                          "upar_phase" => 0.0),
    "krook_collisions" => OptionsDict("use_krook" => true),
    "reactions" => OptionsDict("electron_ionization_frequency" => 0.0,
                               "ionization_frequency" => 0.7071067811865476,
                               "charge_exchange_frequency" => 1.0606601717798214),
    "ion_source_1" => OptionsDict("active" => true,
                                  "z_profile" => "gaussian",
                                  "z_width" => 0.25,
                                  "source_strength" => 2.8284271247461903,
                                  "source_T" => 2.0),
    "ion_source_2" => OptionsDict("active" => true,
                                  "z_profile" => "wall_exp_decay",
                                  "z_width" => 0.25,
                                  "source_strength" => 0.7071067811865476,
                                  "source_T" => 0.2),
    "timestepping" => OptionsDict("type" => "SSPRK4",
                                  "nstep" => 20000,
                                  "dt" => 7.071067811865475e-5,
                                  "nwrite" => 20000,
                                  "nwrite_dfns" => 20000,
                                  "steady_state_residual" => true),
    "ion_numerical_dissipation" => OptionsDict("force_minimum_pdf_value" => 0.0),
    "electron_numerical_dissipation" => OptionsDict("force_minimum_pdf_value" => 0.0),
   )

kinetic_electron = deepcopy(kinetic_electron_boltzmann_setup)
kinetic_electron["output"]["run_name"] = "kinetic_electron"
kinetic_electron["composition"]["electron_physics"] = "kinetic_electrons"
kinetic_electron["timestepping"] = OptionsDict("type" => "PareschiRusso2(2,2,2)",
                                               "kinetic_electron_solver" => "implicit_time_evolving",
                                               "kinetic_electron_preconditioner" => "lu",
                                               "kinetic_ion_solver" => "full_explicit_ion_advance",
                                               "adaptive" => false,
                                               "nstep" => 10,
                                               "dt" => 7.0710678118654756e-6,
                                               "nwrite" => 100,
                                               "nwrite_dfns" => 100,
                                              )
kinetic_electron["electron_timestepping"] = OptionsDict("nstep" => 5000000,
                                                        "dt" => 1.4142135623730951e-5,
                                                        "maximum_dt" => Inf,
                                                        "nwrite" => 10000,
                                                        "nwrite_dfns" => 100000,
                                                        "decrease_dt_iteration_threshold" => 5000,
                                                        "increase_dt_iteration_threshold" => 0,
                                                        "cap_factor_ion_dt" => 10.0,
                                                        "initialization_residual_value" => 1.0e0,
                                                        "converged_residual_value" => 0.1,
                                                       )
kinetic_electron["nonlinear_solver"] = OptionsDict("nonlinear_max_iterations" => 1000,
                                                   "rtol" => 1.0e-15,
                                                   "atol" => 1.0e-17,
                                                   "linear_restart" => 5,
                                                   "preconditioner_update_interval" => 100,
                                                  )

kinetic_electron_setup = recursive_merge(kinetic_electron,
                                         OptionsDict("timestepping" => OptionsDict("nstep" => kinetic_electron["timestepping"]["nwrite"])))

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

    accuracy_order_rms = OrderedDict{String, mk_float}()
    accuracy_order_max = OrderedDict{String, mk_float}()
    error_rms = OrderedDict{String, Vector{mk_float}}()
    error_max = OrderedDict{String, Vector{mk_float}}()
    if global_rank[] == 0
        run_info = get_run_info_no_setup(output_dirs...; dfns=true)
        variables_to_check = ["phi", "density", "parallel_particle_flux", "parallel_pressure", "f"]
        if run_info[1].composition.n_neutral_species > 0
            push!(variables_to_check, "density_neutral", "n_uz_neutral", "pz_neutral", "f_neutral")
        end
        if run_info[1].composition.electron_physics === kinetic_electrons
            push!(variables_to_check, "electron_parallel_pressure", "f_electron")
        end
        for varname in variables_to_check
            x = get_variable(run_info, varname; is=1)

            final_x = selectdim(x[end], ndims(x[end]), size(x[end], ndims(x[end])))
            errors = [selectdim(this_x, ndims(this_x), size(this_x, ndims(this_x))) .- final_x for this_x ∈ x[1:end-1]]

            this_error_rms = [sqrt(mean(err.^2)) for err ∈ errors]
            this_error_max = [maximum(abs.(err)) for err ∈ errors]

            ratios_rms = [this_error_rms[i] / this_error_rms[i+1] for i ∈ 1:length(this_error_rms)-1]
            ratios_max = [this_error_max[i] / this_error_max[i+1] for i ∈ 1:length(this_error_max)-1]

            # Expect the errors to reduce by factors of 2^p at each step, where p is the order
            # of accuracy. Then p=log2(ratio). Take the minimum to be conservative.
            error_rms[varname] = this_error_rms
            error_max[varname] = this_error_max
            accuracy_order_rms[varname] = minimum(log2.(ratios_rms))
            accuracy_order_max[varname] = minimum(log2.(ratios_max))
        end
        close_run_info(run_info)
    end

    return error_rms, error_max, accuracy_order_rms, accuracy_order_max
end

function test_accuracy(input_dict, setup_input1=nothing, setup_input2=nothing;
                       rtol=0.1, imex=false, max_order=1000)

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
        @long push!(methods, ("SSPRK3", 3),
                             ("RKF5(4)", 5),
                             ("Fekete6(4)", 4),
                             ("Fekete4(2)", 2),
                            )
    else
        methods = Tuple{String,Int64}[]
    end
    # KennedyCarpenterARK437 is a 4th order IMEX method, and seems to give relatively
    # large minimum errors on some tests - not sure why exactly but skip for now. Could be
    # useful to revisit this if implicit ion shape function advance is implemented that
    # allows taking significantly longer timesteps, that would allow probing whether
    # convergence order is as expected when the error is large enough and whether the
    # issue is related to numerical stability or to rounding error.
    push!(methods, #("KennedyCarpenterARK437", 4),
                   ("KennedyCarpenterARK324", 3),
                   ("PareschiRusso2(3,3,2)", 2),
                   ("PareschiRusso3(4,3,3)", 3),
                  )
    @long push!(methods, ("PareschiRusso2(2,2,2)", 2),
                         ("PareschiRusso2(3,2,2)", 2),
                         ("EulerIMEX", 1),
                        )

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
            @testset "$varname" for varname ∈ keys(accuracy_order_rms)
                # If expected_order>max_order then the order is too high to be measurable for
                # this case, because there is a minimum error due to rounding error, numerical
                # noise (etc?) - if a method is too accurate it will hit the minimum error,
                # and then decreasing dt will not increase accuracy, so the accuracy cannot be
                # measured.
                if expected_order ≤ max_order
                    if expected_order == 1
                        # Sometimes the accuracy on 1st order methods comes out around 1.2.
                        # This doesn't seem like a problem, so allow.
                        @test 0.9 ≤ accuracy_order_rms[varname] ≤ 1.3
                        @test 0.9 ≤ accuracy_order_max[varname] ≤ 1.3
                    else
                        @test isapprox(accuracy_order_rms[varname], expected_order; rtol)
                        @test isapprox(accuracy_order_max[varname], expected_order; rtol)
                    end
                else
                    # If the order is too high, the test should fail. Check this so that we
                    # know to revisit if something changes.
                    @test_broken isapprox(accuracy_order_rms[varname], expected_order; rtol)
                    @test_broken isapprox(accuracy_order_max[varname], expected_order; rtol)
                    # Want to be sure that these failures are because the largest error was
                    # small.
                    @test error_rms[varname][1] < 2.0e-10
                    @test error_max[varname][1] < 1.0e-9
                end
            end
        end
    end

    #if global_rank[] == 0
    #    # Delete output directory to avoid using too much disk space
    #    rm(realpath(test_output_directory); recursive=true)
    #end
    return nothing
end

function runtests()
    @testset "timestepper accuracy" verbose = use_verbose begin
        @testset "$(input_dict["output"]["run_name"])" verbose = use_verbose for
            (input_dict, setup_input1, setup_input2, imex, max_order) ∈ [(sound_wave, nothing, nothing, false, 3),
                                                                         (sound_wave_split1, nothing, nothing, false, 3),
                                                                         (sound_wave_split2, nothing, nothing, false, 3),
                                                                         (sound_wave_split3, nothing, nothing, false, 3),
                                                                         (wall_bc, wall_bc_setup, nothing, false, 3),
                                                                         (wall_bc_split1, wall_bc_split1_setup, nothing, false, 2),
                                                                         (wall_bc_split2, wall_bc_split2_setup, nothing, false, 2),
                                                                         (wall_bc_split3, wall_bc_split3_setup, nothing, false, 2),
                                                                         (recycling, recycling_setup, nothing, false, 2),
                                                                         # The recycling_split1 case doesn't manage to achive the expected order
                                                                         # yet. Expect to get at least 2nd order here. Still working on it...
                                                                         (recycling_split1, recycling_split1_setup, nothing, false, 1),
                                                                         (recycling_split2, recycling_split2_setup, nothing, false, 2),
                                                                         (recycling_split3, recycling_split3_setup, nothing, false, 2),
                                                                         (kinetic_electron, kinetic_electron_boltzmann_setup, kinetic_electron_setup, true, 2),
                                                                        ]
            println("  - $(input_dict["output"]["run_name"])")
            test_accuracy(input_dict, setup_input1, setup_input2; imex, max_order)
        end
    end
    return nothing
end

end # TimeStepperAccuracy

using .TimeStepperAccuracy
TimeStepperAccuracy.runtests()
