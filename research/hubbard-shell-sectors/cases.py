from models import Graph
# Different shapes, shells, particle counts, edge twists, and diagonal hoppings.
train=[Graph(x,2,bc+'O',n) for x,n in [(4,2),(4,3),(4,4),(5,2),(5,3),(5,4),(5,5),(6,3),(6,4)] for bc in ('P','O','A')]
test=[Graph(3,3,bc,n) for n in (2,3,4) for bc in ('PP','OO','PO')]+[
      Graph(4,3,bc,n) for n in (2,3,4) for bc in ('PP','OO','PO','AO')]+[
      Graph(4,3,bc,3,t) for bc in ('PP','OO') for t in (-0.25,0.25)]+[
      Graph(4,4,bc,2) for bc in ('PP','OO','AP')]
targets=[4,8,12]
