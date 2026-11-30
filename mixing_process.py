"""CBE 162 blending-vessel worked example: Parts (a)-(d).

Important: (a) is the physically derived model, (b) is the exam's
explicitly incorrect nonlinear model, and (c)/(d) stipulate a distinct
state-space structure. Do not identify their coefficients with each other.
"""

import sympy as sp
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt


def print_section(heading):
    print('\n' + '=' * 78)
    print(heading)
    print('=' * 78)


def main():
    # Symbolic model variables, with assumptions only where required.
    x, h, q1, q2, q = sp.symbols('x h q1 q2 q', real=True)
    alpha, beta, Ac, rho1, rho2 = sp.symbols(
        'alpha beta A_c rho_1 rho_2', real=True, nonzero=True)
    xs, hs, q1s, q2s, qs = sp.symbols('x_s h_s q1_s q2_s q_s', real=True)
    rho = alpha + beta * x

    # PART A: physically correct total and component mass balances.
    print_section('PART A — correct variable-density balances')
    # rho*Ac*h stores total mass; rho*x*Ac*h stores mass of A.
    numer_A = rho1 * q1 * (1 - x) - rho2 * q2 * x
    xdot_correct = numer_A / (Ac * h * rho)
    hdot_correct = (rho1 * q1 + rho2 * q2 - rho * q) / (Ac * rho) - (
        beta * h / rho
    ) * xdot_correct
    print('rho(x) =', rho)
    print('dx/dt [correct] =', sp.factor(xdot_correct))
    print('dh/dt [correct] =', sp.factor(hdot_correct))
    # Verify balances, including the density-change term.
    total_residual = sp.simplify(
        Ac * (rho * hdot_correct + beta * h * xdot_correct)
        - (rho1 * q1 + rho2 * q2 - rho * q)
    )
    species_residual = sp.simplify(
        Ac * (x * (rho * hdot_correct + beta * h * xdot_correct)
              + rho * h * xdot_correct)
        - (rho1 * q1 - rho * x * q)
    )
    assert total_residual == 0 and species_residual == 0
    print('Total mass balance residual:', total_residual)
    print('A-component mass balance residual:', species_residual)

    # PART B: take the explicitly INCORRECT model as stipulated.
    print_section('PART B — linearization of the STIPULATED INCORRECT model')
    f1 = (q1 - q * x) / (beta * x * Ac * h)
    f2 = (q1 + q2 - q) / (beta**2 * x**2 * Ac)
    vars_state = sp.Matrix([x, h]); vars_input = sp.Matrix([q1, q2, q])
    Araw = sp.Matrix([f1, f2]).jacobian(vars_state)
    Braw = sp.Matrix([f1, f2]).jacobian(vars_input)
    ss_subs = {x: xs, h: hs, q1: qs * xs, q2: qs * (1 - xs), q: qs}
    Ab = sp.simplify(Araw.subs(ss_subs))
    Bb = sp.simplify(Braw.subs(ss_subs))
    print('f1 =', f1)
    print('f2 =', f2)
    print('Steady state requires q1_s = q_s*x_s, q2_s = q_s*(1-x_s)')
    print('A_b ='); sp.pprint(Ab)
    print('B_b ='); sp.pprint(Bb)
    assert sp.simplify(Bb[1, 2] + 1/(beta**2*xs**2*Ac)) == 0
    assert sp.simplify(Bb[0, 0] - 1/(beta*xs*Ac*hs)) == 0

    # PART C: distinct GIVEN state-space matrices (not equal to Part B).
    print_section('PART C — transfer-function matrix from stipulated A and B')
    s = sp.symbols('s')
    a11, a12, a21, a22 = sp.symbols('a_11 a_12 a_21 a_22', real=True)
    b14, b21, b23 = sp.symbols('b_14 b_21 b_23', real=True)
    A = sp.Matrix([[a11, a12], [a21, a22]])
    B = sp.Matrix([[0, 0, b14], [b21, b23, 0]])
    C = sp.eye(2)
    D = sp.zeros(2, 3)
    M = s * sp.eye(2) - A
    p = sp.factor(M.det())
    Minv = M.inv().applyfunc(sp.factor)
    G = (C * Minv * B + D).applyfunc(sp.factor)
    print('A ='); sp.pprint(A)
    print('B ='); sp.pprint(B)
    print('sI-A ='); sp.pprint(M)
    print('Characteristic polynomial p(s) = det(sI-A) =', p)
    print('(sI-A)^(-1) ='); sp.pprint(Minv)
    print('G(s) = C(sI-A)^(-1)B + D ='); sp.pprint(G)
    expected = sp.Matrix([
        [a12*b21/p, a12*b23/p, (s-a22)*b14/p],
        [(s-a11)*b21/p, (s-a11)*b23/p, a21*b14/p],
    ])
    assert all(sp.simplify(v) == 0 for v in G - expected)

    # PART D: assume a11<0, a12=a21=a22=0, b_ij>0.
    print_section('PART D — poles, reduced channel zeros, and step response')
    part_d = {a12: 0, a21: 0, a22: 0}
    Gd = G.subs(part_d).applyfunc(sp.cancel)
    pd = sp.factor(p.subs(part_d))
    print('p_d(s) =', pd)
    print('Eigenvalues from p_d(s)=0:', [0, a11])
    print('Reduced G_d(s) ='); sp.pprint(Gd)
    labels = [['q1 -> x', 'q2 -> x', 'q -> x'],
              ['q1 -> h', 'q2 -> h', 'q -> h']]
    for i in range(2):
        for j in range(3):
            expression = sp.cancel(Gd[i, j])
            if expression == 0:
                print(labels[i][j], ': no transfer path')
                continue
            num, den = sp.fraction(expression)
            zeros = sp.solve(sp.Eq(num, 0), s) if num.has(s) else []
            poles = sp.solve(sp.Eq(den, 0), s)
            print(f'{labels[i][j]}: G={expression}; poles={poles}; finite zeros={zeros}')
    assert Gd == sp.Matrix([[0, 0, b14/(s-a11)], [b21/s, b23/s, 0]])
    print('Conclusion: simple pole at s=0 => not BIBO stable; no finite RHP channel zeros.')

    # Illustrative, dimensionless case: a11=-1, b14=1, b21=1, b23=0.8.
    # One positive step in q (composition output) and one in q1 (height output).
    a11_val, b14_val, b21_val, b23_val = -1.0, 1.0, 1.0, 0.8
    def ode(t, state):
        xdev, hdev = state
        dq1 = 1.0  # independent step change in q1
        dq2 = 0.0
        dq = 1.0   # independent step change in q
        return [a11_val * xdev + b14_val * dq,
                b21_val * dq1 + b23_val * dq2]
    time = np.linspace(0, 5, 251)
    sol = solve_ivp(ode, (0, 5), [0.0, 0.0], t_eval=time,
                    rtol=1e-10, atol=1e-12)
    assert sol.success
    assert np.max(np.abs(sol.y[0] - (1 - np.exp(-time)))) < 1e-7
    assert np.max(np.abs(sol.y[1] - time)) < 1e-7

    fig, ax = plt.subplots(figsize=(8, 4.6))
    ax.plot(time, sol.y[0], label=r'Composition deviation $\bar{x}(t)$ (stable)')
    ax.plot(time, sol.y[1], label=r'Level deviation $\bar{h}(t)$ (integrating)')
    ax.set_xlabel('Time (arbitrary units)')
    ax.set_ylabel('Deviation (illustrative units)')
    ax.set_title('Part (d): stable composition vs. integrating level')
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig('mixing_part_d_step_responses.png', dpi=180)
    plt.close(fig)
    print('Saved mixing_part_d_step_responses.png')
    print('All symbolic and numerical checks passed.')


if __name__ == '__main__':
    main()
