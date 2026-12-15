module coll_krook_tests

# Test generated from TOML input files

include("setup.jl")

using Base.Filesystem: tempname
using moment_kinetics.MPI

using moment_kinetics.interpolation: interpolate_to_grid_z
using moment_kinetics.load_data: get_run_info_no_setup, close_run_info,
                                 postproc_load_variable
using moment_kinetics.utils: merge_dict_with_kwargs!

# default inputs for tests
dkions_n10 = OptionsDict(
 "output" => OptionsDict(
     "display_timing_info" => false
    ),
 "r" => OptionsDict(
     "ngrid" => 1,
     "nelement" => 1
    ),
 "evolve_moments" => OptionsDict(
     "pressure" => true,
     "density" => true,
     "moments_conservation" => true,
     "parallel_flow" => true
    ),
 "ion_species_1" => OptionsDict(
     "initial_temperature" => 0.3333333333333333,
     "initial_density" => 40.0
    ),
 "krook_collisions" => OptionsDict(
     "use_krook" => true,
     "frequency_option" => "reference_parameters"
    ),
 "vpa" => OptionsDict(
     "ngrid" => 6,
     "discretization" => "chebyshev_pseudospectral",
     "nelement" => 31,
     "L" => 14.0,
     "element_spacing_option" => "coarse_tails8.660254037844386",
     "bc" => "zero"
    ),
 "z" => OptionsDict(
     "ngrid" => 5,
     "discretization" => "chebyshev_pseudospectral",
     "nelement" => 20,
     "L" => 1.4,
     "bc" => "wall"
    ),
 "vpa_IC_ion_species_1" => OptionsDict(
     "initialization_option" => "gaussian",
     "density_amplitude" => 1.0,
     "temperature_amplitude" => 0.0,
     "density_phase" => 0.0,
     "upar_amplitude" => 0.0,
     "temperature_phase" => 0.0,
     "upar_phase" => 0.0
    ),
 "composition" => OptionsDict(
     "T_e" => 0.8,
     "electron_physics" => "boltzmann_electron_response",
     "n_ion_species" => 1,
     "n_neutral_species" => 0
    ),
 "ion_source_2" => OptionsDict(
     "source_type" => "density_midpoint_control",
     "source_T" => 0.1,
     "active" => true,
     "PI_density_controller_I" => 5.0,
     "source_strength" => 40.0,
     "z_profile" => "wall_exp_decay",
     "PI_density_controller_P" => 7.0,
     "PI_density_target_amplitude" => 10.0,
     "z_width" => 0.2
    ),
 "z_IC_ion_species_1" => OptionsDict(
     "initialization_option" => "gaussian",
     "density_amplitude" => 0.001,
     "temperature_amplitude" => 0.0,
     "density_phase" => 0.0,
     "upar_amplitude" => 1.4142135623730951,
     "temperature_phase" => 0.0,
     "upar_phase" => 0.0
    ),
 "ion_source_1" => OptionsDict(
     "PI_temperature_controller_I" => 500.0,
     "source_type" => "temperature_midpoint_control",
     "source_T" => 1.5,
     "active" => true,
     "PI_temperature_target_amplitude" => 0.3333333333333333,
     "source_strength" => 14.0,
     "z_profile" => "super_gaussian_4",
     "PI_temperature_controller_P" => 500.0,
     "z_width" => 0.38
    ),
 "timestepping" => OptionsDict(
     "nstep" => 4000,
     "steady_state_residual" => true,
     "dt" => 0.0005,
     "nwrite" => 2000,
     "type" => "SSPRK4",
     "nwrite_dfns" => 2000,
     "print_nT_live" => true
    )
)

coll_krook_n10 = recursive_merge(dkions_n10,
                               OptionsDict(
 "vpa" => OptionsDict(
     "ngrid" => 1,
     "nelement" => 1,
    ),
 "composition" => OptionsDict(
     "ion_physics" => "coll_krook_ions"
    ),
 "z" => OptionsDict(
     "ngrid" => 6,
     "nelement" => 40,
    ),
 "timestepping" => OptionsDict(
     "nstep" => 25000,
     "dt" => 2.0e-5,
     "nwrite" => 2500,
     "nwrite_dfns" => 2500,
    )
))

dkions_n1 = recursive_merge(dkions_n10,
                               OptionsDict(
 "ion_source_2" => OptionsDict(
     "source_strength" => 4.0,
     "PI_density_target_amplitude" => 1.0
    ),
 "vpa" => OptionsDict(
     "nelement" => 41
    ),
 "ion_source_1" => OptionsDict(
     "source_strength" => 1.4
    ),
 "timestepping" => OptionsDict(
     "nstep" => 400,
     "nwrite" => 200,
     "nwrite_dfns" => 200
    ),
 "z" => OptionsDict(
     "nelement" => 32
    ),
 "ion_species_1" => OptionsDict(
     "initial_density" => 4.0
    )
))

coll_krook_n1 = recursive_merge(dkions_n1,
                               OptionsDict(
 "vpa" => OptionsDict(
     "ngrid" => 1,
     "nelement" => 1,
    ),
 "z" => OptionsDict(
     "ngrid" => 6,
     "nelement" => 40,
    ),
 "composition" => OptionsDict(
     "ion_physics" => "coll_krook_ions"
    ),
 "timestepping" => OptionsDict(
     "nstep" => 250000,
     "dt" => 2.0e-6,
     "nwrite" => 25000,
     "nwrite_dfns" => 25000,
    )
))

dkions_n100 = recursive_merge(dkions_n10,
                               OptionsDict(
 "ion_source_2" => OptionsDict(
     "PI_density_controller_I" => 500.0,
     "source_strength" => 200.0,
     "PI_density_controller_P" => 700.0,
     "PI_density_target_amplitude" => 100.0
    ),
 "vpa" => OptionsDict(
     "nelement" => 41
    ),
 "ion_source_1" => OptionsDict(
     "source_strength" => 140.0
    ),
 "timestepping" => OptionsDict(
     "nstep" => 80,
     "dt" => 0.0002,
     "nwrite" => 40,
     "nwrite_dfns" => 40
    ),
 "z" => OptionsDict(
     "nelement" => 32
    ),
 "ion_species_1" => OptionsDict(
     "initial_density" => 130.0
    )
))

coll_krook_n100 = recursive_merge(dkions_n100,
                               OptionsDict(
 "vpa" => OptionsDict(
     "ngrid" => 1,
     "nelement" => 1,
    ),
 "z" => OptionsDict(
     "ngrid" => 6,
     "nelement" => 40,
    ),
 "composition" => OptionsDict(
     "ion_physics" => "coll_krook_ions"
    ),
 "timestepping" => OptionsDict(
     "nstep" => 25000,
     "dt" => 2.0e-5,
     "nwrite" => 2500,
     "nwrite_dfns" => 2500,
    )
))


# Here choose the names for each test
dkions_n10 = recursive_merge(dkions_n10,
                               OptionsDict("output" => OptionsDict("run_name" => "dkions_n10.0_for_test_generation")))
coll_krook_n10 = recursive_merge(coll_krook_n10,
                               OptionsDict("output" => OptionsDict("run_name" => "coll_krook_n10.0")))
dkions_n1 = recursive_merge(dkions_n1,
                               OptionsDict("output" => OptionsDict("run_name" => "dkions_n1.0_for_test_generation")))
coll_krook_n1 = recursive_merge(coll_krook_n1,
                               OptionsDict("output" => OptionsDict("run_name" => "coll_krook_n1.0")))
dkions_n100 = recursive_merge(dkions_n100,
                               OptionsDict("output" => OptionsDict("run_name" => "dkions_n100.0_for_test_generation")))
coll_krook_n100 = recursive_merge(coll_krook_n100,
                               OptionsDict("output" => OptionsDict("run_name" => "coll_krook_n100.0")))

"""
Run a test for a single set of parameters
"""
function run_test_with_restart(dkions_test_input, coll_krook_test_input, expected_phi; rtol=1.e-12, atol=1.e-12, args...)
    # by passing keyword arguments to run_test, args becomes a Tuple of Pairs which can be
    # used to update the default inputs

    # Make a copy to make sure nothing modifies the input Dicts defined in this test
    # script.
    dkions_input = deepcopy(dkions_test_input)
    coll_krook_input = deepcopy(coll_krook_test_input)

     # Convert keyword arguments to a unique name
    dkions_name = dkions_input["output"]["run_name"]
    if length(args) > 0
        dkions_name = string(dkions_name, "_", (string(k, "-", v, "_") for (k, v) in args)...)  
        # Remove trailing "_"
        dkions_name = chop(dkions_name)
    end

    # Convert keyword arguments to a unique name
    coll_krook_name = coll_krook_input["output"]["run_name"]
    if length(args) > 0
        coll_krook_name = string(coll_krook_name, "_", (string(k, "-", v, "_") for (k, v) in args)...)

        # Remove trailing "_"
        coll_krook_name = chop(coll_krook_name)
    end

    # Provide some progress info
    println("    - testing ", coll_krook_name)

    # Update default inputs with values to be changed
    merge_dict_with_kwargs!(dkions_input; args...)
    dkions_input["output"]["run_name"] = dkions_name
    # Suppress console output while running
    phi = undef
    quietoutput() do
        # run simulation
        run_moment_kinetics(dkions_input)

        # now run the coll_krook simulation restarting from the dkions output
        name_of_restart_file = dkions_name * ".dfns.h5"
        run_moment_kinetics(coll_krook_input, restart = joinpath(
            realpath(dkions_input["output"]["base_directory"]),
            dkions_name, name_of_restart_file))
    end
    MPI.Barrier(MPI.COMM_WORLD)

    if global_rank[] == 0
        quietoutput() do
            # Load and analyse output
            #########################

            path = joinpath(realpath(coll_krook_input["output"]["base_directory"]), coll_krook_name)

            # open the output file(s)
            run_info = get_run_info_no_setup(path)

            # load fields data
            phi_zrt = postproc_load_variable(run_info, "phi")

            close_run_info(run_info)
            
            phi = phi_zrt[:,1,:]
        end

        # Regression test
        actual_phi = phi[begin:3:end, end]
        if expected_phi == nothing
            # Error: no expected input provided
            println("data tested would be: ", actual_phi)
            @test false
        else
            @test isapprox(actual_phi, expected_phi, rtol=rtol, atol=atol)
        end
    end
    MPI.Barrier(MPI.COMM_WORLD)
end

function runtests()
    # Create a temporary directory for test output
    test_output_directory = get_MPI_tempdir()

    @testset "coll_krook tests" verbose=use_verbose begin
        println("coll_krook tests")
        @testset "coll_krook_test_n1.0" begin
            dkions_n1["output"]["base_directory"] = test_output_directory
            coll_krook_n1["output"]["base_directory"] = test_output_directory
            run_test_with_restart(dkions_n1, coll_krook_n1,
                 [-0.1902110948595552, -0.0379698007239686, -0.00570087980308459,
                  0.028089332273345147, 0.03440275148241452, 0.02811699397674426,
                  0.023361359579923746, 0.018339977575340612, 0.00910440063018309,
                  0.0038177313260055975, -0.0037357481271395286, -0.010651096265307115,
                  -0.014679824277961877, -0.020393584558486888, -0.022453159040773968,
                  -0.024061063099554345, -0.023913538941934348, -0.022900027545776247,
                  -0.019391167128259494, -0.01674548904015297, -0.012110605635809865,
                  -0.006911887727407761, -0.0032390258707284594, 0.003543500642060695,
                  0.007152675114220748, 0.012254060353850987, 0.016943085111471176,
                  0.019813757645435113, 0.024384103180901565, 0.026468352245566693,
                  0.029004964780645234, 0.03085251030989626, 0.03169527640469359,
                  0.032380850596428014, 0.03228792090665798, 0.03154043788893173,
                  0.030067989550755556, 0.02867679320687795, 0.025323317090581457,
                  0.023072092969339698, 0.019214133144301065, 0.014787389442886517,
                  0.011533407144371472, 0.005119322227142293, 0.0014598109685506433,
                  -0.004040658766393349, -0.00941760334527068, -0.012830178468386924,
                  -0.018300428004932066, -0.020679858860061344, -0.023176742275180254,
                  -0.024195727227950693, -0.02393355574170751, -0.021381067445633062,
                  -0.018876280568458054, -0.013864716078093892, -0.0074890000920642755,
                  -0.002685084613958828, 0.00680361023218987, 0.012062866263429691,
                  0.01941582135410808, 0.026277889562483638, 0.028881230023461154,
                  0.032784487329487765, 0.020020562059796083, -0.011887036997069767,
                  -0.07096225226010171]
                )
        end
        @testset "coll_krook_test_n10" begin
            dkions_n10["output"]["base_directory"] = test_output_directory
            coll_krook_n10["output"]["base_directory"] = test_output_directory
            run_test_with_restart(dkions_n10, coll_krook_n10,
                 [1.5830007560975512, 1.8493777654672436, 1.9057248462855185,
                  1.9481757669453086, 1.9567717855719022, 1.951676795622515,
                  1.9368253285587032, 1.922508038619717, 1.8933434611703,
                  1.8760793473776987, 1.8512096620712457, 1.826946952079707,
                  1.8116300607113633, 1.7852524818823754, 1.772257074197623,
                  1.7543274225231256, 1.7384546286826552, 1.7286410518478843,
                  1.7128961265226168, 1.705300117170987, 1.695608777888187,
                  1.687514724413462, 1.683043682945086, 1.6761409980519044,
                  1.672863488117551, 1.6680996328353044, 1.6639068991692376,
                  1.661286109369883, 1.6572794252453253, 1.6553734937025764,
                  1.6531853909364624, 1.6515046926606747, 1.650828759712894,
                  1.6501781141485647, 1.6503154523357015, 1.650905668129163,
                  1.6522492187930244, 1.653417150511655, 1.6564466428956721,
                  1.6583848737103655, 1.661878763364515, 1.6657905687029868,
                  1.6688211005362856, 1.674675451538817, 1.678184075209011,
                  1.683906966449342, 1.691155454438921, 1.6968648483055717,
                  1.709531961022054, 1.7174461121849256, 1.7307536028825024,
                  1.745677539960957, 1.7569003777444232, 1.7794853455851734,
                  1.793178798433285, 1.8147954485954654, 1.838321401012673,
                  1.8546276798738486, 1.885935579857572, 1.9024764184396223,
                  1.926014373689592, 1.9445372685338627, 1.9539947874245258,
                  1.95320163579539, 1.9416015515174276, 1.8947164127751077,
                  1.786913731535377]
                )
        end
        @testset "coll_krook_test_n100" begin
            dkions_n100["output"]["base_directory"] = test_output_directory
            coll_krook_n100["output"]["base_directory"] = test_output_directory
            run_test_with_restart(dkions_n100, coll_krook_n100,
                 [3.850896349306188, 3.9811910949439033, 4.0357239741508755,
                  4.101764283247285, 4.125664036324973, 4.148308691042987,
                  4.160908139804051, 4.164680364666521, 4.164316291190292,
                  4.160426636072794, 4.151743196238929, 4.139510542179667,
                  4.129916672704119, 4.108969109140435, 4.096518848462658,
                  4.076526076325634, 4.055299086948415, 4.040338102303953,
                  4.012475692286909, 3.9970387332167627, 3.9741496963845706,
                  3.951304029524929, 3.935943303317202, 3.9070821003041525,
                  3.89064812936321, 3.864387270333488, 3.835363011799659,
                  3.8145328263699634, 3.777129578269422, 3.7589696626023548,
                  3.736929552326574, 3.721270087310652, 3.714370177784656,
                  3.708753322756124, 3.7095453432620022, 3.715598685742764,
                  3.72787483875039, 3.7397212724095477, 3.769004090899777,
                  3.788270877318151, 3.8191069937968454, 3.849399455638404,
                  3.868405501218426, 3.900040287444169, 3.9161552514546667,
                  3.9392594426975744, 3.962094968189086, 3.9774615192315275,
                  4.005814194389045, 4.021112640127102, 4.043634354154082,
                  4.065429125848231, 4.0795952002715135, 4.103618206002202,
                  4.115885264446811, 4.132004876799375, 4.145740022220859,
                  4.153097962351852, 4.162937822032609, 4.165206150876728,
                  4.164247242299764, 4.155977024289146, 4.145970053778972,
                  4.113077429224818, 4.085664904428992, 4.02447613190965,
                  3.9361860219916176]
                )
        end
    end

    if global_rank[] == 0
        # Delete output directory to avoid using too much disk space
        rm(realpath(test_output_directory); recursive=true)
    end
end

end

using .coll_krook_tests

coll_krook_tests.runtests()
