"""ab/gpu.py TILES.tsv: SCAN2's AB-model objective (Laplace, tiles of 100) batched over tiles and parameter sets in
PyTorch: float64 on the CPU vs float32 on the Apple GPU (MPS). Checks the values against abgp (C) and times
batches of S random parameter sets."""
import sys, time, math, torch
rows = [l.split() for l in open(sys.argv[1]).read().splitlines()[1:]]
T = {}
for p, h1, h2, t in rows: T.setdefault(int(t), []).append((float(p), float(h1), float(h1) + float(h2)))
tiles = [v for v in T.values() if len(v) == 100]
X = torch.tensor([[r[0] for r in t] for t in tiles], dtype=torch.float64)
Y = torch.tensor([[r[1] for r in t] for t in tiles], dtype=torch.float64)
D = torch.tensor([[r[2] for r in t] for t in tiles], dtype=torch.float64)
R2 = (X[:, :, None] - X[:, None, :]) ** 2          # [T, n, n]

def objective(params, dev, dt, iters=10, jitter=0.0):
    """params [S, 4] = a, log10 b, c, log10 d -> logp [S] (sum over tiles), fixed Newton iterations from f = 0."""
    p = params.to(dev, dt); r2 = R2.to(dev, dt); y = Y.to(dev, dt); d = D.to(dev, dt)
    a, b, c, dd = p[:, 0], 10 ** p[:, 1], p[:, 2], 10 ** p[:, 3]
    K = torch.exp(a[:, None, None, None] - r2[None] / (b ** 2)[:, None, None, None]) \
      + torch.exp(c[:, None, None, None] - r2[None] / (dd ** 2)[:, None, None, None])   # [S, T, n, n]
    S, Tn, n = K.shape[0], K.shape[1], K.shape[2]
    I = torch.eye(n, device=dev, dtype=dt)
    f = torch.zeros(S, Tn, n, device=dev, dtype=dt)
    for _ in range(iters):
        s = torch.sigmoid(f); w = d * s * (1 - s); sw = torch.sqrt(w); g = y - d * s; bv = w * f + g
        A = I + sw[..., :, None] * K * sw[..., None, :] + jitter * I
        L = torch.linalg.cholesky(A)
        u = sw * (K @ bv[..., None])[..., 0]
        u = torch.cholesky_solve(u[..., None], L)[..., 0]
        av = bv - sw * u
        f = (K @ av[..., None])[..., 0]
    logp = (-av * f / 2 + y * f - d * torch.nn.functional.softplus(f)).sum((1, 2)) \
           - torch.log(torch.diagonal(L, dim1=-2, dim2=-1)).sum((1, 2))
    return logp

grid = [float(v) for v in open(sys.argv[2]).read().splitlines()[1].split('\t')] if len(sys.argv) > 2 else None
mps = torch.device('mps'); cpu = torch.device('cpu')
if grid:
    th = torch.tensor([[grid[0], math.log10(grid[1]), grid[2], math.log10(grid[3])]], dtype=torch.float64)
    print('at the grid fit: SCAN2 %.4f | torch cpu f64 %.4f | mps f32 %.4f' % (grid[4], objective(th, cpu, torch.float64).item(),
          objective(th, mps, torch.float32).item()))
torch.manual_seed(1)
LO = torch.tensor([-7, 2, -7, 2.]); HI = torch.tensor([2, 4, 2, 6.])
for S in (1, 16, 64):
    P = LO + (HI - LO) * torch.rand(S, 4, dtype=torch.float64)
    t0 = time.time(); ref = objective(P, cpu, torch.float64); t_cpu = time.time() - t0
    objective(P[:1], mps, torch.float32); torch.mps.synchronize()
    t0 = time.time(); g32 = objective(P, mps, torch.float32); torch.mps.synchronize(); t_gpu = time.time() - t0
    bad = torch.isnan(g32.cpu()).sum().item()
    err = (g32.cpu().double() - ref).abs()
    ok = ~torch.isnan(err)
    print(f'S={S:3d}: cpu f64 {t_cpu:.2f} s ({1e3*t_cpu/S:.1f} ms/set), mps f32 {t_gpu:.2f} s ({1e3*t_gpu/S:.1f} ms/set); '
          f'f32 NaN {bad}, |f32-f64| median {err[ok].median().item():.3g} max {err[ok].max().item():.3g}; '
          f'ranks agree on the best: {int(torch.argmax(torch.nan_to_num(g32.cpu(), -1e30))) == int(torch.argmax(ref))}')
