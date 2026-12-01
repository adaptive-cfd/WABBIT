module module_wing_deformation
    use module_globals
    use module_ini_files_parser_mpi

    implicit none
    PRIVATE

    PUBLIC :: add_deformation_velocity, check_deformation_velocity, material2wing, wing2material
    PUBLIC :: deformation_model


    type deformation_model

        ! Initialise variables for the deformed wing. These variables are given in the section [deformation] as part of the wing kinematics.
        character(len=clong) :: model_name
        character(len=clong) :: filename
        character(len=clong) :: units

        ! define the axis of the flexion line. Wing deformation occurs around flexion lines, where veins stiffen the membrane (Hsu 2024). 
        ! we define this as the angle in rad between y^(mat)_(right wing) and the flexion line in question, as well as defining a pivot point through which the flexion line passes.
        ! for bluebottles, this corresponds to the claval flexion line (Hsu 2024).  

        real(kind=rk) :: flexion_angle
        real(kind=rk) :: pivot_flexion(1:3)
        LOGICAL :: deinsect_verbose = .true.

        ! a twist offset is problematic when we have an fseries, since the function is then no longer separable. 
        ! to mitigate this, we store the twist offset as a separate array of fourier coefficients, which is added to alpha (feathering angle) in the main flapping motion subroutine.
        ! this also allows us to separate the twisting into pitching of the wing and deformation, and is helpful for exmperimental measurements which describe the twist with an offset.

        real(kind=rk) :: twistOffset_ai(10)
        real(kind=rk) :: twistOffset_bi(10)
        real(kind=rk) :: twistOffset_a0 = 0.0_rk

        ! WalkerTaylor_clean lets the user define the wing kinematics in the general kinematics ini file.

        real(kind=rk), ALLOCATABLE :: ai_Dalpha_gradient(:)
        real(kind=rk), ALLOCATABLE :: bi_Dalpha_gradient(:)
        real(kind=rk) :: a0_Dalpha_gradient = 0.0_rk 
        integer :: nfft_Dalpha_gradient = 0
        real(kind=rk) :: dDalpha_dy=0.0_rk
        real(kind=rk) :: dDalpha_dydt=0.0_rk

        real(kind=rk), ALLOCATABLE :: ai_Dalpha_offset(:)
        real(kind=rk), ALLOCATABLE :: bi_Dalpha_offset(:)
        real(kind=rk) :: a0_Dalpha_offset = 0.0_rk
        integer :: nfft_Dalpha_offset = 0

    end type


    contains

    subroutine material2wing(time, x_mat, model, side)

        implicit none

        ! Map material coordinates inherent to the wing to their position in wing coordinates.
        ! x_mat^(mat) -> x_mat^(w)

        type(deformation_model), intent(in) :: model
        real(kind=rk), intent(in) :: time
        real(kind=rk), intent(inout) :: x_mat(1:3)
        character(len=1), intent(in) :: side

        real(kind=rk) :: A_tilde, D_alpha_tilde, dA_tilde_dt, dD_alpha_tilde_dy
        real(kind=rk) :: D_alpha, dDalpha_dy
        real(kind=rk) :: normalisation
        real(kind=rk) :: x_w, y_w, z_w, x_n, y_n, z_n

        real(kind=rk) ::  x_c_mat_w(1:3), x_wing(1:3), e_n_mat_w(1:3), e_x_mat_w(1:3), e_y_mat_w(1:3), de_n_mat_w_dt(1:3), de_x_mat_w_dt(1:3), de_y_mat_w_dt(1:3), R_y(1:3, 1:3), dR_y_dalpha(1:3, 1:3), x_tmp(1:3), A_tmp(1:3, 1:3)
        ! is this wing on the left or right side ?
        select case (model%model_name)
             case("walkerTaylor_clean")

                x_wing = x_mat

                ! Implement a twisting model according to Walker, S. M., & Taylor, G. K. (n.d.). A semi-empirical model of the aerodynamics of manoeuvring insect flight.
                ! A continuous mapping is used here to describe the mapping x^(mat) -> x^(w), in which cross sections of the wing's midplane are rotated.
                ! by a local twisting angle around the axis from the wing root to the wing tip ( equivalent to the wing's y - axis).
                ! This twisting angle distribution Dalpha(y^(mat)) is assumed to be linear and is thus characterised by a single gradient dDalpha/dt per wing per timestep.

                ! The rigid wing plane coincides with the material coordinates of the wing.
                x_c_mat_w = x_mat

                ! define the midplane coordinates of the wing by setting the z-component to 0
                x_c_mat_w(3) = 0
                
                ! calculate the deformation angle
                dDalpha_dy = -model%dDalpha_dy

                ! Flip the angle sign for the left wing (in the convention of Walker and Taylor, the gradient is described in the right wing COS).
                if (side == "L") then
                    dDalpha_dy = -dDalpha_dy
                endif

                D_alpha = dDalpha_dy * x_mat(2)

                ! factor to normalise our bases
                normalisation = 1 / sqrt(dDalpha_dy ** 2 * x_mat(1) ** 2 + 1)

                ! row wise calculation of the surface normal. Derived from the cross product of the derivatives that lie tangential to the twisted midplane.
                e_n_mat_w(1) = -normalisation * sin(D_alpha)
                e_n_mat_w(2) = -normalisation * dDalpha_dy * x_mat(1)
                e_n_mat_w(3) = normalisation * cos(D_alpha)

                ! section-wise rotation of the material midplane by Dalpha(y^(mat))
                x_c_mat_w(1) = cos(D_alpha)*x_mat(1)
                x_c_mat_w(2) = x_mat(2)
                x_c_mat_w(3) = sin(D_alpha)*x_mat(1)

                ! Add thickness to the wing by extruding the wing normally to the twisted midplane. 
                ! This method of extrusion allows us to assume constant thickness of the material wing, 
                ! meaning that our constant-thickness assumption needed for many SDFs, e.g. the flat plygonal wing,
                ! stays accurate. Note that the mapping is neverthless NOT volume-preserving, especially for large extrusions or high deformation.
                ! For conventional wing thickness of ~3% and a twisting gradient of up to roughly 150°/R, this warping remains acceptable. 
                ! This can be double-checked using a rectangular planiform wing as an "edge case" (contains the maximum possible distance to the rotation axis).
                x_wing(1) = x_c_mat_w(1) + x_mat(3) * e_n_mat_w(1) 
                x_wing(2) = x_c_mat_w(2) + x_mat(3) * e_n_mat_w(2) 
                x_wing(3) = x_c_mat_w(3) + x_mat(3) * e_n_mat_w(3) 

                x_mat = x_wing
            case default
                call abort(23673, "model not selected!")
        end select
    end subroutine material2wing

    subroutine wing2material(time, x_w, model, side)

    ! Inverse of material2wing: wing coordinates -> material coordinates.
    ! The (x, z*N) plane is the material (x, z*N) rotated by D_alpha(y_mat), so for a given y_mat
    ! x_mat and z_mat follow in closed form, and the problem reduces to one scalar equation in y_mat.

    implicit none
    real(kind=rk), intent(in)    :: time
    real(kind=rk), intent(inout) :: x_w(1:3)
    type(deformation_model), intent(in) :: model
    character(len=1), intent(in) :: side

    real(kind=rk) :: x_mat(1:3), rho2, y_lo, y_hi, S, C, D_alpha, dDalpha_dy
    real(kind=rk) :: normalisation, w, f, df, y_new
    integer :: it
    logical :: newton_ok

    dDalpha_dy = -model%dDalpha_dy

    ! walker and taylor define their angles relative to the right wing
    if (side == "L") then
        dDalpha_dy = -dDalpha_dy
    endif

    ! bracket for y_mat: |x_mat * w| <= (x_w^2 + z_w^2) / 2, hence f(y_lo) <= 0 <= f(y_hi)
    ! bound the result in order to handle overlapping geometry
    rho2 = x_w(1) ** 2 + x_w(3) ** 2
    y_lo = x_w(2) - 0.5_rk * abs(dDalpha_dy) * rho2
    y_hi = x_w(2) + 0.5_rk * abs(dDalpha_dy) * rho2

    x_mat(2) = x_w(2)   ! initial guess: rigid case

    do it = 1, 100
        D_alpha = dDalpha_dy * x_mat(2)
        S = sin(D_alpha)
        C = cos(D_alpha)

        ! rotate (x_w, z_w) back by -D_alpha
        x_mat(1) =  x_w(1) * C + x_w(3) * S
        w        = -x_w(1) * S + x_w(3) * C

        f = x_mat(2) - x_w(2) - dDalpha_dy * x_mat(1) * w
        if (abs(f) < 1.0e-13_rk * (1.0_rk + abs(x_w(2)))) exit

        ! keep the bracket valid
        if (f > 0.0_rk) then
            y_hi = x_mat(2)
        else
            y_lo = x_mat(2)
        endif

        df = 1.0_rk + dDalpha_dy ** 2 * (x_mat(1) ** 2 - w ** 2)
        newton_ok = abs(df) > 1.0e-14_rk
        if (newton_ok) then
            y_new = x_mat(2) - f / df
            if (y_new <= y_lo .or. y_new >= y_hi) newton_ok = .false.
        endif
        if (.not. newton_ok) y_new = 0.5_rk * (y_lo + y_hi)   ! bisection fallback

        x_mat(2) = y_new
    end do

    ! recompute everything with the final y_mat
    D_alpha = dDalpha_dy * x_mat(2)
    S = sin(D_alpha)
    C = cos(D_alpha)

    x_mat(1) =  x_w(1) * C + x_w(3) * S
    w        = -x_w(1) * S + x_w(3) * C

    ! w = z_mat * normalisation, so divide (N must use the final x_mat(1))
    normalisation = 1 / sqrt(dDalpha_dy ** 2 * x_mat(1) ** 2 + 1)
    x_mat(3) = w / normalisation

    x_w = x_mat

end subroutine wing2material

    subroutine add_deformation_velocity(time, x_wing, u_s_w, model, side)
        type(deformation_model), intent(in) :: model
        real(kind=rk), intent(in) :: time
        real(kind=rk), intent(inout) :: u_s_w(1:3)
        real(kind=rk), intent(in) :: x_wing(1:3)
        character(len=1), intent(in) :: side
        real(kind=rk) :: A_tilde
        real(kind=rk) :: D_alpha, D_alphadot,A_tildedot,normalisation,normalisationdot, D_alpha_tilde, dA_tilde_dt, dD_alpha_tilde_dy, dDalpha_dy, dDalpha_dydt
        real(kind=rk) :: x_w, y_w, z_w, x_n, y_n, z_n
        real(kind=rk) :: u_midplane(1:3), u_displaced(1:3)
        real(kind=rk) ::  x_c_mat_w(1:3), x_mat(1:3), e_n_mat_w(1:3), e_x_mat_w(1:3), e_y_mat_w(1:3), de_n_mat_w_dt(1:3), de_x_mat_w_dt(1:3), de_y_mat_w_dt(1:3), R_y(1:3, 1:3), dR_y_dalpha(1:3, 1:3), x_tmp(1:3), A_tmp(1:3, 1:3)

        select case (model%model_name)
            
            case("walkerTaylor_clean")

                ! The deformation velocity is calculated in the frame of the rigid wing system and describes the velocity component of the deforming wing relative to the rigid wing system.
                ! Out-of-plane velocity components introduced by the flapping motion are accounted for separately, since this rotational velocity is applied to the deformed wing in 
                ! the main SDF subroutine. 

                x_mat = x_wing

                x_c_mat_w = x_mat
                x_c_mat_w(3) = 0

                ! At the beginning I calculated using active rotations rather than passive rotations, as should have been the norm. The angle is therefore negated  here instead of 
                ! changing all the signs that follow.
                ! calculate the deformation angle

                dDalpha_dy = -model%dDalpha_dy
                dDalpha_dydt = -model%dDalpha_dydt

                if (side == "L") then
                    dDalpha_dy = -dDalpha_dy
                    dDalpha_dydt = -dDalpha_dydt
                endif

                D_alpha = dDalpha_dy * x_mat(2)

                ! factor to rescale our normal to 1
                normalisation = 1.0_rk / sqrt( &
                    1.0_rk + (x_c_mat_w(1) * dDalpha_dy)**2 )

                normalisationdot = -normalisation**3 * &
                   x_c_mat_w(1)**2 * &
                   dDalpha_dy * &
                   dDalpha_dydt

                ! row wise calculation of the time derivative of the surface normal, i.e. the velocity component itroduced by a point's distance from the midplane

                de_n_mat_w_dt(1) = normalisationdot * sin(D_alpha) &
                                    + normalisation * cos(D_alpha) * &
                                    dDalpha_dydt * x_c_mat_w(2)

                de_n_mat_w_dt(2) = normalisationdot * x_c_mat_w(1) * &
                                        dDalpha_dy &
                                    - normalisation * x_c_mat_w(1) * &
                                        dDalpha_dydt

                de_n_mat_w_dt(3) = - normalisationdot * cos(D_alpha) &
                    - normalisation * sin(D_alpha) * &
                    dDalpha_dydt * x_c_mat_w(2)

                ! finally we can calculate the velocity. Start by calculating the velocity of the material centre plane and then add the velocity component through the distance normal to the surface

                ! Calculate the velocity of the wing's midplane.

                u_midplane(1) = -x_c_mat_w(1) * sin(D_alpha) * &
                        dDalpha_dydt * x_c_mat_w(2)

                u_midplane(2) = 0.0_rk

                u_midplane(3) = x_c_mat_w(1) * cos(D_alpha) * &
                        dDalpha_dydt * x_c_mat_w(2)

                ! Add the velocity component due to the changing normal.

                u_displaced(1) = u_midplane(1) - &
                        x_mat(3) * de_n_mat_w_dt(1)

                u_displaced(2) = u_midplane(2) - &
                        x_mat(3) * de_n_mat_w_dt(2)

                u_displaced(3) = u_midplane(3) - &
                        x_mat(3) * de_n_mat_w_dt(3)

                u_s_w = u_s_w + u_displaced
                                
                end select


    end subroutine add_deformation_velocity


    subroutine check_deformation_velocity(x_tip_w, us_tip_w, time,M_g2b,M_b2w,x_pivot_b, &
        xc_body_g, vc_body_g, rot_rel_wing_w,rot_body_b, model, side, rigid)
        real(kind=rk), intent(in) :: time
        real(kind=rk),intent(in)::M_g2b(1:3,1:3),M_b2w(1:3,1:3),x_pivot_b(1:3),rot_rel_wing_w(1:3),rot_body_b(1:3), xc_body_g(3), vc_body_g(3)
        type(deformation_model), intent(in) :: model
        character(len=1), intent(in) :: side
        real(kind=rk),intent(inout)::x_tip_w(3), us_tip_w(3)
        real(kind=rk) :: x_tip_mat(3), v_tmp(3)
        logical, INTENT(IN):: rigid

        v_tmp = 0.0_rk
        x_tip_mat = x_tip_w

        ! debugging purposes: Deform the wing coordinates and calculate the deformation velocity. 

        if (.not. rigid) then
            call wing2material(time, x_tip_mat, model, side)
        end if
        
        if (.not. rigid) then
            call add_deformation_velocity(time, x_tip_w, v_tmp, model, side)
        end if
        us_tip_w = v_tmp
        x_tip_w =x_tip_mat
    end subroutine check_deformation_velocity

end module module_wing_deformation