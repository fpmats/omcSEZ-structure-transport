#!/usr/bin/env python
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

mpl.rcParams["font.weight"] = "bold"
mpl.rcParams["axes.labelweight"] = "bold"
plt.rcParams['font.size'] =  20
plt.rcParams['axes.linewidth'] = 2

OmcE = {'energies':[ -32.27,-17.60, 43.50, 6.37, -32.27,], # Edited to match image of system
        'couplings':[[15.94,4.66 , 13.72, 1.21]], # Edited to match image of system
        'order':["4'",'1','2','3','4'],
        }
OmcS = {'energies':[16.94, 18.99, -37.09, 68.52, -37.69, -29.67, 16.94], # Edited to match image of system
        'couplings':[[9.65, 29.27, 3.15, 28.75, 6.13, 8.13]], # Edited to match image of system
        'order':['1','2','3','4','5','6',"1'"],
        }
OmcZ = {'energies':[-49.17, 15.57, 15.89, 3.73, -6.70, 70.23, -61.88, 12.33, -49.17], # Edited to match image of system
        'couplings':[ # Used as reference to build things further below.
                    [25.65, 3.67, 15.22, 3.80, 4.05, 5.33, 10.16, 15.27,],
                    [0.0, 0.0, 18.71, 0.0, 0.0, 0.0],
                    ],
        'order':["8'",'1','2','3','4','5','6','7','8'],
        }


s=2400
width=0.2
e = np.array(OmcE['energies'])
e -= np.min(e)
x = range(e.shape[0])

fig, ax = plt.subplots(1,1,
                        figsize=(12,6),
                       )
ax.set_title('b)',fontweight='bold')
ax.set_ylabel('Relative Site Energy (meV)')
ax.set_xlabel('Site')

ax.scatter(x,e,c='r',s=s,linewidth=3,marker='_',label='Energy')
ax.set_xticks(x,labels=OmcE['order'])

for i, coupling in enumerate(OmcE['couplings'][0]):
    x_start = x[i]
    y_start = e[i]
    x_end = x[i + 1]
    y_end = e[i + 1]

    ax.annotate('', xy=(x_end-0.15, y_end), xycoords='data',
                xytext=(x_start+0.15, y_start), textcoords='data',
                arrowprops=dict(arrowstyle="<->", lw=2, color='black'))

    mid_x = (x_start + x_end) / 2
    mid_y = (y_start + y_end) / 2

    if abs(y_start-y_end) < 0.1*(max(e)-min(e)):
        coupling_text = ax.text(mid_x,
                                mid_y + float(0.75*(np.abs(y_start - y_end))),
                                f'{coupling}', fontsize=20,
                                ha='center', color='green', fontweight='bold',
                               )
    elif y_start > y_end:
        coupling_text = ax.text(mid_x + float(0.2*(np.abs(x_start - x_end))),
                                mid_y + int(0.01*(np.abs(y_start - y_end))),
                                f'{coupling}', fontsize=20,
                                ha='center', color='green', fontweight='bold',
                               )
    elif y_start < y_end:
        coupling_text = ax.text(mid_x - float(0.2*(np.abs(x_start - x_end))),
                                mid_y + int(0.01*(np.abs(y_start - y_end))),
                                f'{coupling}', fontsize=20,
                                ha='center', color='green', fontweight='bold',
                               )
fig.tight_layout()
ax.set_ylim(0,135)
# fig.subplots_adjust(left=None, bottom=None, right=None, top=None, wspace=None, hspace=0.5)
fig.savefig('OmcE_energies_couplings.png',transparent=True,dpi=600)

# Now OmcZ
s=2400
width=0.2
es = np.array(OmcZ['energies'])
es -= np.min(es)
xs = range(es.shape[0])
e = np.delete(es,4)
x = np.delete(xs,4)
fig, ax = plt.subplots(1,1,
                        figsize=(12,6),
                       )
ax.set_title('c)',fontweight='bold')
ax.set_ylabel('Relative Site Energy (meV)')
ax.set_xlabel('Site')

ax.scatter(x,e,c='r',s=s,linewidth=3,marker='_',label='Energy')
ax.set_xticks(xs,labels=OmcZ['order'])

for i, coupling in enumerate([25.65, 3.67, 15.22, 18.71, 5.33, 10.16, 15.27,]):
    x_start = x[i]
    y_start = e[i]
    
    x_end = x[i + 1]
    y_end = e[i + 1]

    ax.annotate('', xy=(x_end-0.25, y_end), xycoords='data',
                xytext=(x_start+0.25, y_start), textcoords='data',
                arrowprops=dict(arrowstyle="<->", lw=2, color='black'))

    mid_x = (x_start + x_end) / 2
    mid_y = (y_start + y_end) / 2

    if coupling == 3.67:
        coupling_text = ax.text(mid_x,
                                mid_y + float(15*(np.abs(y_start - y_end))),
                                f'{coupling}', fontsize=20,
                                ha='center', color='green', fontweight='bold',
                               )
    elif coupling == 18.71:
        coupling_text = ax.text(mid_x - float(0.2*(np.abs(x_start - x_end))),
                                mid_y + float(0.01*(np.abs(y_start - y_end))),
                                f'{coupling}', fontsize=20,
                                ha='center', color='green', fontweight='bold',
                               )
    elif abs(y_start-y_end) < 0.1*(max(e)-min(e)):
        coupling_text = ax.text(mid_x,
                                mid_y + float(0.75*(np.abs(y_start - y_end))),
                                f'{coupling}', fontsize=20,
                                ha='center', color='green', fontweight='bold',
                               )
    elif y_start > y_end:
        coupling_text = ax.text(mid_x + float(0.4*(np.abs(x_start - x_end))),
                                mid_y + int(0.01*(np.abs(y_start - y_end))),
                                f'{coupling}', fontsize=20,
                                ha='center', color='green', fontweight='bold',
                               )
    elif y_start < y_end:
        coupling_text = ax.text(mid_x - float(0.4*(np.abs(x_start - x_end))),
                                mid_y + int(0.01*(np.abs(y_start - y_end))),
                                f'{coupling}', fontsize=20,
                                ha='center', color='green', fontweight='bold',
                               )
ax.scatter(xs[4],es[4],c='r',s=s,linewidth=3,marker='_',label='Energy',linestyle=':')
ax.annotate('', xy=(xs[4]-0.25, es[4]), xycoords='data',
                    xytext=(xs[3]+0.25, es[3]), textcoords='data',
                    arrowprops=dict(arrowstyle="<->", lw=2, color='black',linestyle=':'))
ax.text((xs[3]+xs[4])/2 + float(0.15*(np.abs(xs[3] - xs[4]))),
        (es[3]+es[4])/2 + int(0.2*(np.abs(es[3] - es[4]))),
        f'3.8', fontsize=20,
        ha='center', color='green', fontweight='bold',)
ax.annotate('', xy=(xs[5]-0.25, es[5]), xycoords='data',
                    xytext=(xs[4]+0.25, es[4]), textcoords='data',
                    arrowprops=dict(arrowstyle="<->", lw=2, color='black',linestyle=':'))
ax.text((xs[5]+xs[4])/2 - float(0.35*(np.abs(xs[5] - xs[4]))),
        (es[5]+es[4])/2 - int(0.1*(np.abs(es[5] - es[4]))),
        f'4.05', fontsize=20,
        ha='center', color='green', fontweight='bold',)


fig.tight_layout()
ax.set_ylim(0,135)
# fig.subplots_adjust(left=None, bottom=None, right=None, top=None, wspace=None, hspace=0.5)
fig.savefig('OmcZ_energies_couplings.png',transparent=True,dpi=600)

# Finally, OmcS
s=2400
width=0.2
e = np.array(OmcS['energies'])
e -= np.min(e)
x = range(e.shape[0])

fig, ax = plt.subplots(1,1,
                        figsize=(12,6),
                       )
ax.set_title('a)',fontweight='bold')
ax.set_ylabel('Relative Site Energy (meV)')
ax.set_xlabel('Site')

ax.scatter(x,e,c='r',s=s,linewidth=3,marker='_',label='Energy')
ax.set_xticks(x,labels=OmcS['order'])

for i, coupling in enumerate(OmcS['couplings'][0]):
    x_start = x[i]
    y_start = e[i]
    x_end = x[i + 1]
    y_end = e[i + 1]

    ax.annotate('', xy=(x_end-0.15, y_end), xycoords='data',
                xytext=(x_start+0.15, y_start), textcoords='data',
                arrowprops=dict(arrowstyle="<->", lw=2, color='black'))

    mid_x = (x_start + x_end) / 2
    mid_y = (y_start + y_end) / 2

    if abs(y_start-y_end) < 0.1*(max(e)-min(e)):
        coupling_text = ax.text(mid_x,
                                mid_y + float(0.8*(np.abs(y_start - y_end))),
                                f'{coupling}', fontsize=20,
                                ha='center', color='green', fontweight='bold',
                               )
    elif y_start > y_end:
        coupling_text = ax.text(mid_x + float(0.35*(np.abs(x_start - x_end))),
                                mid_y + int(0.01*(np.abs(y_start - y_end))),
                                f'{coupling}', fontsize=20,
                                ha='center', color='green', fontweight='bold',
                               )
    elif y_start < y_end:
        coupling_text = ax.text(mid_x - float(0.35*(np.abs(x_start - x_end))),
                                mid_y + int(0.01*(np.abs(y_start - y_end))),
                                f'{coupling}', fontsize=20,
                                ha='center', color='green', fontweight='bold',
                               )
fig.tight_layout()
ax.set_ylim(0,135)
# fig.subplots_adjust(left=None, bottom=None, right=None, top=None, wspace=None, hspace=0.5)
fig.savefig('OmcS_energies_couplings.png',transparent=True,dpi=600)

# The three pngs were combined by hand to make the main text figure for site energies and couplings.
