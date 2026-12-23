import random as rd
import numpy as np

def gillespie(cap, lam, mu, length, n0):
    t = 0
    n = n0
    times = [0]
    states = [n0]
    stop = False
    while stop == False:
        a = 0
        if n < cap:
            a = lam
        b = 0
        if n > 0:
            b = mu
        if a + b == 0:
            stop = True
        else:
            t = t + rd.expovariate(a + b)
            if t >= length:
                stop = True
            else:
                # a bike comes back with probability a / (a + b)
                if rd.random() < a / (a + b):
                    n = n + 1
                else:
                    n = n - 1
                times.append(t)
                states.append(n)
    return times, states

def gillespie_slots(cap, lams, mus, h, n0):
    times = [0]
    states = [n0]
    n = n0
    for k in range(len(lams)):
        # slot k starts from the state reached at the end of slot k - 1
        t, s = gillespie(cap, lams[k], mus[k], h, n)
        for j in range(1, len(t)):
            times.append(k * h + t[j])
            states.append(s[j])
        n = s[len(s) - 1]
    return times, states

def sample(times, states, grid):
    res = [0] * len(grid)
    j = 0
    for i in range(len(grid)):
        while j + 1 < len(times) and times[j + 1] <= grid[i]:
            j = j + 1
        res[i] = states[j]
    return res

def estimate(bikes, free, step):
    nb_in = 0
    nb_out = 0
    t_in = 0
    t_out = 0
    for i in range(len(bikes) - 1):
        d = bikes[i + 1] - bikes[i]
        if d > 0:
            nb_in = nb_in + d
        if d < 0:
            nb_out = nb_out - d
        # exposure: a return needs a free dock, a take needs a bike
        if free[i] > 0:
            t_in = t_in + step
        if bikes[i] > 0:
            t_out = t_out + step
    return nb_in, t_in, nb_out, t_out

def interval(nb, expo):
    rate = nb / expo
    m = np.exp(1.96 / np.sqrt(nb))
    return rate, rate / m, rate * m

def stationary(cap, lam, mu):
    rho = lam / mu
    p = np.zeros(cap + 1)
    s = 0
    for n in range(cap + 1):
        p[n] = rho ** n
        s = s + p[n]
    return p / s

def generator(cap, lam, mu):
    q = np.zeros((cap + 1, cap + 1))
    for n in range(cap + 1):
        if n < cap:
            q[n, n + 1] = lam
            q[n, n] = q[n, n] - lam
        if n > 0:
            q[n, n - 1] = mu
            q[n, n] = q[n, n] - mu
    return q

def spectral_gap(cap, lam, mu):
    return lam + mu - 2 * np.sqrt(lam * mu) * np.cos(np.pi / (cap + 1))

def laws(cap, lams, mus, h, n0):
    p = np.zeros(cap + 1)
    p[n0] = 1
    res = [p]
    for k in range(len(lams)):
        q = generator(cap, lams[k], mus[k])
        # one minute transition matrix by uniformisation
        big = lams[k] + mus[k] + 1
        jump = np.eye(cap + 1) + q / big
        term = np.eye(cap + 1)
        mat = np.eye(cap + 1)
        for j in range(1, 40):
            term = (term @ jump) * (big / 60 / j)
            mat = mat + term
        mat = np.exp(-big / 60) * mat
        for i in range(round(60 * h)):
            p = p @ mat
            res.append(p)
    return np.array(res)

def quantile(p, level):
    s = 0
    for n in range(len(p)):
        s = s + p[n]
        if s >= level:
            return n
    return len(p) - 1

def mean_hitting(q, target):
    # m(n) = E_n[T] solves q m = -1 outside the target, m = 0 on it
    others = []
    for n in range(len(q)):
        if (n in target) == False:
            others.append(n)
    a = np.zeros((len(others), len(others)))
    for i in range(len(others)):
        for j in range(len(others)):
            a[i, j] = q[others[i], others[j]]
    x = np.linalg.solve(a, -np.ones(len(others)))
    m = np.zeros(len(q))
    for i in range(len(others)):
        m[others[i]] = x[i]
    return m

assert quantile([0.2, 0.5, 0.3], 0.5) == 1
assert abs(stationary(2, 1, 1)[0] - 1 / 3) < 1e-12
