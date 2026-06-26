# Graph Magma Algebras Kütüphanesi Kullanım Kılavuzu

Bu kılavuz, `graph_magma_algebras` paketinin temel kullanımını açıklar. Paket, `graphMagmaAlgebras.ipynb` araştırma defterinden ayrıştırılarak SageMath içinde çağırılabilir bir kütüphane haline getirilmiştir.

Paketin ana amacı, sonlu blok-ayrışımlı iki-değerli çizge magma cebirleriyle çalışmaktır:

\[
G = U_1 \oplus \cdots \oplus U_r, \qquad U_i \cong K_p \text{ veya } N_q.
\]

Burada `K` complete/tam blok, `N` null blok anlamına gelir. Örneğin

```python
[('K', 2), ('N', 3)]
```

verisi

\[
K_2 \oplus N_3
\]

çizgesini temsil eder.

---

## 1. Kurulum

Paket SageMath gerektirir. Normal Python ortamında `pip install sage` ile kurulması beklenmemelidir. Paketi Sage Python ortamında kurun.

```bash
unzip graph_magma_algebras_lib.zip
cd graph-magma-algebras-lib
sage -python -m pip install -e .
```

Kurulumu hızlıca test etmek için:

```bash
sage -python
```

ardından:

```python
from sage.all import QQ
from graph_magma_algebras import GraphMagma, GraphMagmaAlgebra

G = GraphMagma([('K', 2), ('N', 2)])
A = GraphMagmaAlgebra(G, base_ring=QQ)
print(A)
```

Beklenen türde bir çıktı:

```text
GraphMagmaAlgebra([('K', 2), ('N', 2)], dim=5)
```

---

## 2. Temel içe aktarma

Yeni önerilen API:

```python
from sage.all import QQ
from graph_magma_algebras import GraphMagma, GraphMagmaAlgebra
```

Notebook ile geriye dönük uyumlu eski adlar da korunmuştur:

```python
from sage.all import QQ
from graph_magma_algebras import graphMagma, GraphMagmaAlg
```

Bu iki kullanım eşdeğerdir:

```python
G1 = GraphMagma([('K', 2), ('N', 2)])
A1 = GraphMagmaAlgebra(G1, base_ring=QQ)

G2 = graphMagma([('K', 2), ('N', 2)])
A2 = GraphMagmaAlg(QQ, G2)
```

Yeni kodlarda `GraphMagma` ve `GraphMagmaAlgebra` adlarını kullanmak daha uygundur.

---

## 3. Bir çizge magması oluşturmak

En temel nesne `GraphMagma` sınıfıdır.

```python
from graph_magma_algebras import GraphMagma

G = GraphMagma([('K', 2), ('N', 3), ('K', 1)])
print(G)
```

Bu şu blok ayrışımını temsil eder:

\[
K_2 \oplus N_3 \oplus K_1.
\]

### 3.1. Çizge verisine erişim

```python
print(G.graph)
print(G.num_blocks)
print(G.num_vertices)
```

Örnek anlamları:

- `G.graph`: blok listesi;
- `G.num_blocks`: blok sayısı;
- `G.num_vertices`: toplam vertex sayısı.

### 3.2. Blok indeksleri

```python
print(G.block_indices(0))       # 0. bloğun vertex indeksleri
print(G.block_indices(1))       # 1. bloğun vertex indeksleri
print(G.representative_index(1)) # 1. bloğun temsilci vertex indeksi
```

Kütüphane içinde bloklar ve vertexler 0'dan başlayarak numaralandırılır.

### 3.3. Incidence matrix ve çarpım tablosu

```python
print(G.Inc)
print(G.multiplication_table)
```

İki-değerli durumda vertex çarpımı şu kurala göre hesaplanır:

\[
u \cdot v =
\begin{cases}
u, & (u,v) \in E,\\
v, & (u,v) \notin E.
\end{cases}
\]

Blok normal formunda önceki bloklardan sonraki bloklara oklar vardır. Aynı `K` bloğu içinde bütün yönlü oklar vardır; aynı `N` bloğu içinde farklı vertexler arasında ok yoktur.

---

## 4. Cebiri oluşturmak

Bir `GraphMagma` nesnesinden `GraphMagmaAlgebra` oluşturulur.

```python
from sage.all import QQ
from graph_magma_algebras import GraphMagma, GraphMagmaAlgebra

G = GraphMagma([('K', 2), ('N', 3)])
A = GraphMagmaAlgebra(G, base_ring=QQ)

print(A)
print(A.dimension())
```

Burada cebirin bazı temel özellikleri:

```python
print(A.graph)        # [('K', 2), ('N', 3)]
print(A.base_ring)    # Rational Field
print(A.basis_names)  # ['1', 'a_0_0', 'a_0_1', ...]
```

Cebirin boyutu:

\[
\dim_F A = 1 + |V(G)|.
\]

Yani `K_2 \oplus N_3` için boyut `1 + 2 + 3 = 6` olur.

---

## 5. Üreteçler ve elemanlarla çalışma

Cebirin vertex üreteçleri iki biçimde alınabilir.

### 5.1. Düz üreteç listesi

```python
print(A.gens)
```

Bu, tüm vertexleri tek bir liste halinde verir.

### 5.2. Bloklara göre iç içe üreteç listesi

```python
print(A.gens_nested)
```

Örneğin:

```python
x, y = A.gens_nested[0]      # K_2 bloğunun iki vertexi
z, w, t = A.gens_nested[1]   # N_3 bloğunun üç vertexi
```

### 5.3. Temel çarpım örnekleri

```python
G = GraphMagma([('K', 2), ('N', 2)])
A = GraphMagmaAlgebra(G, base_ring=QQ)

x, y = A.gens_nested[0]  # K_2 bloğu
z, w = A.gens_nested[1]  # N_2 bloğu

print(x * y)  # K bloğunda ok var; sonuç x
print(y * x)  # K bloğunda ters yönde de ok var; sonuç y
print(z * w)  # N bloğunda ok yok; sonuç w
print(w * z)  # N bloğunda ok yok; sonuç z
print(x * z)  # önceki blok sonraki bloğa gider; sonuç x
print(z * x)  # z'den x'e ok yok; sonuç x
```

Son iki satırda görüldüğü gibi farklı bloklardan iki vertex çarpıldığında, daha soldaki/önceki bloktaki vertex baskın hale gelir.

### 5.4. Lineer birleşimler

Cebir elemanları katsayı vektörleriyle temsil edilir; string parsing kullanılmaz.

```python
a = x - y
b = A.one() - z
c = 2*x + 3*w - A.one()

print(a)
print(b)
print(c)
print(a * b)
```

Bir elemanın koordinat vektörünü almak için:

```python
print(A.coordinate_vector(c))
```

---

## 6. Lokal projektif ayrışım

Kütüphane, makaledeki standart lokal projektif ayrışımı doğrudan üretir:

\[
A = Au_1 \oplus A(u_2-u_1) \oplus \cdots \oplus A(u_r-u_{r-1}) \oplus A(1-u_r).
\]

Kodda:

```python
G = GraphMagma([('K', 2), ('N', 3), ('K', 2)])
A = GraphMagmaAlgebra(G, base_ring=QQ)

print(A.local_decomposition)
```

Aynı bilgi metotla da alınabilir:

```python
print(A.get_decomposition())
```

Notebook uyumlu eski metot:

```python
print(A.getDecomposition())
```

Eğer çizgede `r` blok varsa, lokal projektif ayrışımda `r+1` parça vardır. Bu parçalar 0'dan `r`'ye kadar indekslenir.

---

## 7. Basit sol ve sağ idealler

Her lokal projektif bileşenin socle/radical kısmındaki basit sol ve sağ idealler hesaplanabilir.

```python
G = GraphMagma([('K', 2), ('N', 3), ('K', 2)])
A = GraphMagmaAlgebra(G, base_ring=QQ)

print(A.simple_left_ideals)
print(A.simple_right_ideals)
```

Belirli bir lokal projektif için:

```python
print(A.get_simple_left_ideals(1))
print(A.get_simple_right_ideals(1))
```

Notebook uyumlu eski adlar:

```python
print(A.getSimpleLeftIdeals(1))
print(A.getSimpleRightIdeals(1))
```

Burada indeks `1`, ayrışımdaki ikinci lokal projektifi gösterir.

---

## 8. İndekompozabl projektif modüller

Sol projektif modül:

```python
P = A.indecomposable_projective(1, side='left')
print(P)
print(P.dimension)
```

Sağ projektif modül:

```python
Q = A.indecomposable_projective(1, side='right')
print(Q)
print(Q.right_module)
```

Notebook uyumlu kullanım:

```python
P_old = A.Indecomposable_Projective(1, side='left')
Q_old = A.Indecomposable_Projective(1, side='right')
```

### 8.1. Projektifin bazını görmek

```python
print(A.get_local_projective_basis(1, side='left'))
print(A.get_local_projective_basis(1, side='right'))
```

Eski ad:

```python
print(A.getLocalProjectiveBasis(1, side='left'))
```

### 8.2. Etki matrislerini almak

```python
actions = A.indecomposable_projective(1, side='left', return_actions=True)
for name, M in actions.items():
    print(name)
    print(M)
```

Bu sözlükte her vertex üreteci için bir etki matrisi bulunur.

---

## 9. İndekompozabl injektif modüller

İnjektif modüller, karşı taraftaki projektiflerin duali alınarak üretilir.

```python
I = A.indecomposable_injective(1, side='left')
print(I)
print(I.dimension)
```

Sağ injektif:

```python
J = A.indecomposable_injective(1, side='right')
print(J)
```

Notebook uyumlu kullanım:

```python
I_old = A.Indecomposable_Injective(1, side='left')
```

---

## 10. Modül işlemleri

`GraphMagmaModule`, cebir üreteçlerinin etki matrisleriyle verilen sonlu boyutlu sol veya sağ modülleri temsil eder.

### 10.1. Socle hesabı

```python
P = A.indecomposable_projective(1, side='left')
soc = P.socle_basis()
print(soc)
```

Notebook uyumlu metot:

```python
P.get_socle()
```

Kütüphanede socle, Jacobson radikalinin annihilator'ı olarak hesaplanır.

### 10.2. Çarpım tablosu / etki tablosu

```python
P.getMultiplicationTable()
```

veya tabloyu veri olarak almak için:

```python
table = P.getMultiplicationTable(return_table=True)
```

### 10.3. Dual modül

```python
D = P.dualize()
print(D)
print(D.right_module)
```

Sol modülün duali sağ modül, sağ modülün duali sol modüldür.

### 10.4. Doğrudan toplam

```python
P0 = A.indecomposable_projective(0, side='left')
P1 = A.indecomposable_projective(1, side='left')
S = P0.direct_sum(P1)
print(S)
print(S.dimension)
```

Doğrudan toplamda iki modülün aynı cebir üzerinde ve aynı tarafta olması gerekir.

### 10.5. Altmodül üretmek

Bir modülün vektör uzayındaki vektörlerden altmodül üretilebilir:

```python
P = A.indecomposable_projective(1, side='left')
v = P.basis[0]
U = P.submodule([v])
print(U)
```

---

## 11. Hom uzayları ve morfizmalar

İki modül arasındaki homomorfizmalar `GraphMagmaModuleMorphismSpace` ile hesaplanır.

```python
from graph_magma_algebras import GraphMagmaModuleMorphismSpace

P = A.indecomposable_projective(1, side='left')
Q = A.indecomposable_projective(2, side='left')

H = GraphMagmaModuleMorphismSpace(P, Q)
print(H.basis)
print(H.embeddings)
print(H.surjectives)
print(H.isomorphisms)
```

Notebook uyumlu kısa ad:

```python
from graph_magma_algebras import GMM_Morph

H = GMM_Morph(P, Q)
```

Bir modülün endomorfizma bazını almak için:

```python
EndP = P.endomorphism_basis()
print(EndP)
```

Eski ad:

```python
print(P.getEndoBasis())
```

---

## 12. Kuiver hesabı

Kuiver verisi doğrudan bloklardan hesaplanır.

```python
G = GraphMagma([('K', 3), ('N', 2), ('K', 1)])
A = GraphMagmaAlgebra(G, base_ring=QQ)

print(A.quiver_data)
print(A.quiver_data.vertices)
print(A.quiver_data.arrows)
print(A.quiver_data.as_dict())
```

Bu örnekte:

- `K_3` bloğu, `0 -> 1` yönünde `2` ok verir;
- `N_2` bloğu, `2 -> 1` yönünde `1` ok verir;
- `K_1` bloğu ok katkısı vermez.

Sage `DiGraph` nesnesine erişmek için:

```python
Q = A.quiver
print(Q)
```

Çoklu ok sayıları için en güvenilir veri `A.quiver_data` nesnesidir.

---

## 13. Jacobson radikali ve `J^2 = 0`

Jacobson radikalinin bazını almak için:

```python
J = A.jacobson_radical_basis()
print(J)
```

Notebook uyumlu nitelik:

```python
print(A.Jacobson_radical)
```

Radikal karesinin sıfır olup olmadığını test etmek için:

```python
print(A.radical_square_is_zero())
```

Blok normal formundan gelen iki-değerli sonlu çizge magma cebirleri için bu değerin `True` olması beklenir.

---

## 14. Örnek 1: `K_2 \oplus N_2`

Bu küçük örnek, temel çarpım ve kuiver bilgisini görmek için uygundur.

```python
from sage.all import QQ
from graph_magma_algebras import GraphMagma, GraphMagmaAlgebra

G = GraphMagma([('K', 2), ('N', 2)])
A = GraphMagmaAlgebra(G, base_ring=QQ)

x, y = A.gens_nested[0]
z, w = A.gens_nested[1]

print('dimension:', A.dimension())
print('basis:', A.basis())
print('x*y:', x*y)
print('z*w:', z*w)
print('local decomposition:', A.local_decomposition)
print('left simples:', A.simple_left_ideals)
print('right simples:', A.simple_right_ideals)
print('quiver:', A.quiver_data)
print('J^2=0:', A.radical_square_is_zero())
```

---

## 15. Örnek 2: `N_2 \oplus N_2`

Bu örnek, makalede öne çıkan küçük ama ayırt edici durumlardan biridir.

```python
from sage.all import QQ
from graph_magma_algebras import GraphMagma, GraphMagmaAlgebra

G = GraphMagma([('N', 2), ('N', 2)])
A = GraphMagmaAlgebra(G, base_ring=QQ)

print(A)
print('local decomposition:', A.local_decomposition)
print('quiver:', A.quiver_data)

P0 = A.indecomposable_projective(0, side='right')
P1 = A.indecomposable_projective(1, side='right')
P2 = A.indecomposable_projective(2, side='right')

print(P0)
print(P1)
print(P2)

print('socle P1:', P1.socle_basis())
print('socle P2:', P2.socle_basis())
```

---

## 16. Örnek 3: Hom uzayı

```python
from sage.all import QQ
from graph_magma_algebras import GraphMagma, GraphMagmaAlgebra, GMM_Morph

G = GraphMagma([('K', 2), ('N', 2)])
A = GraphMagmaAlgebra(G, base_ring=QQ)

P = A.indecomposable_projective(1, side='left')
H = GMM_Morph(P, P)

print('Hom dimension:', len(H.basis))
print('basis morphisms:')
for f in H.basis:
    print(f)

print('isomorphisms:', H.isomorphisms)
```

---

## 17. Örnek 4: Sonlu cisim üzerinde çalışma

Çekirdek hesaplarda `QQ` sabitlenmiş değildir; Sage temel cisimleri kullanılabilir.

```python
from sage.all import GF
from graph_magma_algebras import GraphMagma, GraphMagmaAlgebra

F = GF(5)
G = GraphMagma([('K', 2), ('N', 3)])
A = GraphMagmaAlgebra(G, base_ring=F)

print(A.base_ring)
print(A.radical_square_is_zero())
print(A.quiver_data)
```

---

## 18. Hızlı API özeti

### `GraphMagma`

| Kullanım | Açıklama |
|---|---|
| `GraphMagma([('K',2),('N',3)])` | Blok-ayrışımlı çizge magması oluşturur. |
| `G.graph` | Blok verisini verir. |
| `G.num_blocks` | Blok sayısı. |
| `G.num_vertices` | Vertex sayısı. |
| `G.block_indices(i)` | `i`. bloğun vertex indeksleri. |
| `G.representative_index(i)` | `i`. bloğun temsilci vertex indeksi. |
| `G.Inc` | Incidence matrix. |
| `G.multiplication_table` | Vertex çarpım tablosu. |

### `GraphMagmaAlgebra`

| Kullanım | Açıklama |
|---|---|
| `GraphMagmaAlgebra(G, base_ring=QQ)` | Cebiri oluşturur. |
| `A.dimension()` | Cebirin boyutu. |
| `A.basis()` | `1` ve vertexlerden oluşan baz. |
| `A.gens` | Tüm vertex üreteçleri. |
| `A.gens_nested` | Bloklara göre vertex üreteçleri. |
| `A.local_decomposition` | Lokal projektif ayrışım üreteçleri. |
| `A.get_simple_left_ideals(i)` | `i`. lokal projektif için basit sol idealler. |
| `A.get_simple_right_ideals(i)` | `i`. lokal projektif için basit sağ idealler. |
| `A.indecomposable_projective(i, side='left')` | İndekompozabl projektif modül. |
| `A.indecomposable_injective(i, side='left')` | İndekompozabl injektif modül. |
| `A.jacobson_radical_basis()` | Jacobson radikali için baz. |
| `A.radical_square_is_zero()` | `J^2=0` kontrolü. |
| `A.quiver_data` | Çoklu ok bilgisiyle kuiver verisi. |
| `A.quiver` | Sage `DiGraph` nesnesi. |

### `GraphMagmaModule`

| Kullanım | Açıklama |
|---|---|
| `M.dimension` | Modül boyutu. |
| `M.right_module` | Sağ modül olup olmadığı. |
| `M.scalar_mults` | Vertex etki matrisleri. |
| `M.action_matrix(a)` | Bir cebir elemanının etki matrisi. |
| `M.act_on(a, v)` | `a` elemanını `v` vektörüne uygular. |
| `M.socle_basis()` | Socle için baz. |
| `M.dualize()` | Dual modül. |
| `M.direct_sum(N)` | Doğrudan toplam. |
| `M.submodule([...])` | Verilen vektörlerin ürettiği altmodül. |
| `M.endomorphism_basis()` | Endomorfizma uzayı baz matrisi listesi. |

### `GraphMagmaModuleMorphismSpace`

| Kullanım | Açıklama |
|---|---|
| `GraphMagmaModuleMorphismSpace(M,N)` | `Hom_A(M,N)` uzayını hesaplar. |
| `H.basis` | Hom uzayı için baz. |
| `H.embeddings` | Baz morfizmaları arasında gömmeler. |
| `H.surjectives` | Baz morfizmaları arasında örtenler. |
| `H.isomorphisms` | Baz morfizmaları arasında izomorfizmalar. |
| `H.splitting_morphisms()` | Baz seviyesinde split eden morfizma araması. |

---

## 19. Dikkat edilmesi gereken noktalar

1. Paket SageMath içindir. Normal Python ortamında Sage nesneleri bulunmadığı için çalışmaz.
2. `GraphMagma` girdisi şu an kararlı API'de blok normal formu bekler: `('K', p)` ve `('N', q)`.
3. Blok, vertex ve projektif indeksleri 0'dan başlar.
4. Kuiver çoklu okları için `A.quiver_data` kullanmak, doğrudan `A.quiver` nesnesini yorumlamaktan daha güvenlidir.
5. `is_indecomposable_by_endomorphism_rank()` yalnızca hızlı ve muhafazakâr bir testtir. Endomorfizma uzayının boyutu 1 ise indekompozabllığı sertifikalar; daha büyükse otomatik olarak dekompozabl demek değildir.
6. Parametrik modül sınıflandırması ve Auslander--Reiten çevirisi bu ilk kararlı sürüme dahil edilmemiştir.

---

## 20. Tipik çalışma akışı

Araştırma amaçlı bir örnek üzerinde çalışırken önerilen akış:

```python
from sage.all import QQ
from graph_magma_algebras import GraphMagma, GraphMagmaAlgebra, GMM_Morph

# 1. Çizgeyi blok verisiyle tanımla
G = GraphMagma([('K', 2), ('N', 3), ('K', 2)])

# 2. Cebiri kur
A = GraphMagmaAlgebra(G, base_ring=QQ)

# 3. Temel yapısal bilgileri kontrol et
print(A.dimension())
print(A.local_decomposition)
print(A.quiver_data)
print(A.radical_square_is_zero())

# 4. Projektif ve injektifleri üret
P1 = A.indecomposable_projective(1, side='left')
I1 = A.indecomposable_injective(1, side='left')

# 5. Socle ve endomorfizmaları incele
print(P1.socle_basis())
print(P1.endomorphism_basis())

# 6. Hom uzayı hesapla
H = GMM_Morph(P1, I1)
print(len(H.basis))
```

Bu akış, küçük örneklerden başlayıp makaledeki lokal projektif/injektif yapıların deneysel olarak incelenmesi için yeterlidir.


## Signature ve taban cismi ile doğrudan cebir kurma

İki-değerli bir graph magma cebiri artık blok imzası ve taban cismi verilerek
doğrudan kurulabilir:

```python
from sage.all import QQ, GF
from graph_magma_algebras import GraphMagmaAlgebra, algebra_from_signature

A = GraphMagmaAlgebra.from_signature((1, -2, 0), base_ring=QQ)
# kanonik blok graph: K_2 \oplus N_3 \oplus K_1

B = algebra_from_signature((-1, 2), base_ring=GF(5))
# kanonik blok graph: N_2 \oplus K_3
```

Burada pozitif `e` girdisi `K_{e+1}`, negatif `e` girdisi `N_{-e+1}`
olarak yorumlanır. `0` girdisi varsayılan olarak `K_1` kabul edilir; istenirse
`zero_kind="N"` kullanılabilir.


## Signature analizi ve temsil tipi katmanı

Yeni sürümde temel araştırma hattı doğrudan kodlanmıştır:

\[
\bsgn(G)\to Q_\epsilon^s\to \text{finite/tame/wild}
\to \text{indecomposable family blueprint}.
\]

Örnek:

```python
from sage.all import QQ
from graph_magma_algebras import GraphMagmaAlgebra, analyze_signature

eps = (1, -1, 2)
A = GraphMagmaAlgebra.from_signature(eps, base_ring=QQ)

A.separated_components()
A.representation_type()
A.projective_layer_table()
A.injective_layer_table()
A.indecomposable_family_blueprint()

analysis = analyze_signature(eps)
analysis.as_dict()
```

Projektif ve injektif Loewy katmanları artık blok-case ayrımı yapmadan signature
formülleriyle hesaplanır:

\[
\operatorname{rad} P_i
\simeq
S_{i+1}^{\max(\epsilon_i,0)}
\oplus
S_{i-1}^{\max(-\epsilon_{i-1},0)},
\]

\[
I_i/S_i
\simeq
S_{i-1}^{\max(\epsilon_{i-1},0)}
\oplus
S_{i+1}^{\max(-\epsilon_i,0)}.
\]

`LoewyTwoModuleData` sınıfı, \(kQ/J^2\)-modüllerini top/radical ve ok matrisleri
üzerinden tutar. Daha sonra bu veri `GraphMagmaModule` aksiyon matrislerine
çevrilebilir:

```python
from graph_magma_algebras import LoewyTwoModuleData

C = A.separated_components()[0]
L = LoewyTwoModuleData.from_interval_support(A, C.vertices)
M = L.to_graph_magma_module()
```

Bu katman ileride uniserial modül üretme yöntemleri için temel köprü olarak
tasarlanmıştır.
