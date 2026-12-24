exec(open('mala_step_diag.py').read().split('for h in')[0])
for h in [2.4, 1.8, 1.2]:
    x, lp = x0.copy(), lp0.copy()
    line = []
    for blk in range(8):
        x, lp, a = mala(x, lp, h, 40)
        line.append(f'{lp.mean():.0f}/{(lp < 0).sum()}')
    print(f'h={h}: mean logpsi / #chains<0 after each 40 steps:', ' '.join(line))
# equilibrium acceptance at these steps from equilibrated uniform walkers
stu = np.load(HERE + '/runs/malafix_uniform/sampler_state.npz', allow_pickle=True)
x0 = stu['x']; lp0 = stu['lp']
for h in [3.6, 2.4, 1.8]:
    x, lp, a = mala(x0.copy(), lp0.copy(), h, 40)
    print(f'equilibrated uniform, h={h}: acc {a:.3f}, logpsi {lp.mean():.1f}')
