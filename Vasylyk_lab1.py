import requests
import numpy as np
import matplotlib.pyplot as plt


url = "https://api.open-elevation.com/api/v1/lookup?locations=48.164214,24.536044|48.164983,24.534836|48.165605,24.534068|48.166228,24.532915|48.166777,24.531927|48.167326,24.530884|48.167011,24.530061|48.166053,24.528039|48.166655,24.526064|48.166497,24.523574|48.166128,24.520214|48.165416,24.517170|48.164546,24.514640|48.163412,24.512980|48.162331,24.511715|48.162015,24.509462|48.162147,24.506932|48.161751,24.504244|48.161197,24.501793|48.160580,24.500537|48.160250,24.500106"

r = requests.get(url)
data = r.json()["results"]

lat = []
lon = []
elev = []

for p in data:
    lat.append(p["latitude"])
    lon.append(p["longitude"])
    elev.append(p["elevation"])

lat = np.array(lat)
lon = np.array(lon)
elev = np.array(elev)

n = len(elev)


# запис у файл
with open("C:/Users/User/Desktop/tabulation","w") as f:
    f.write("i lat lon elev\n")
    for i in range(n):
        f.write(f"{i} {lat[i]:.6f} {lon[i]:.6f} {elev[i]:.2f}\n")


# формула відстані
def hav(lat1,lon1,lat2,lon2):

    R = 6371000

    a1 = np.radians(lat1)
    a2 = np.radians(lat2)

    d1 = np.radians(lat2-lat1)
    d2 = np.radians(lon2-lon1)

    t = np.sin(d1/2)**2 + np.cos(a1)*np.cos(a2)*np.sin(d2/2)**2

    return 2*R*np.arctan2(np.sqrt(t),np.sqrt(1-t))


dist = [0]

for i in range(1,n):
    d = hav(lat[i-1],lon[i-1],lat[i],lon[i])
    dist.append(dist[-1] + d)

x = np.array(dist)
y = elev

print("Довжина:",x[-1])


# метод прогонки
def progonka(x,y):

    m=len(x)
    h=np.diff(x)

    A=np.zeros(m)
    B=np.zeros(m)
    C=np.zeros(m)
    D=np.zeros(m)

    B[0]=1
    B[-1]=1

    for i in range(1,m-1):
        A[i]=h[i-1]
        B[i]=2*(h[i-1]+h[i])
        C[i]=h[i]
        D[i]=6*((y[i+1]-y[i])/h[i]-(y[i]-y[i-1])/h[i-1])

    for i in range(1,m):
        k=A[i]/B[i-1]
        B[i]-=k*C[i-1]
        D[i]-=k*D[i-1]

    M=np.zeros(m)
    M[-1]=D[-1]/B[-1]

    for i in range(m-2,-1,-1):
        M[i]=(D[i]-C[i]*M[i+1])/B[i]

    return M


def spline(x,y,M,t):

    for i in range(len(x)-1):

        if x[i]<=t<=x[i+1]:

            h=x[i+1]-x[i]
            dx=t-x[i]

            s=y[i]
            s+=((y[i+1]-y[i])/h - h*(2*M[i]+M[i+1])/6)*dx
            s+=M[i]*dx**2/2
            s+=(M[i+1]-M[i])/(6*h)*dx**3

            return s


M = progonka(x,y)

xx = np.linspace(x[0],x[-1],500)
yy = np.array([spline(x,y,M,t) for t in xx])


nodes=[10,15,20]

plt.figure()
plt.plot(xx,yy,color="black",linewidth=3,label="full")

errors={}

for k in nodes:

    ids=np.linspace(0,n-1,k,dtype=int)

    xs=x[ids]
    ys=y[ids]

    Ms=progonka(xs,ys)

    yy2=np.array([spline(xs,ys,Ms,t) for t in xx])

    err=np.abs(yy-yy2)
    errors[k]=err

    print("\n",k,"вузлів")
    print("max:",np.max(err))
    print("avg:",np.mean(err))

    plt.plot(xx,yy2,label=str(k))
    plt.scatter(xs,ys)

plt.legend()
plt.grid()
plt.title("Сплайни")
plt.show()


plt.figure()

for k in nodes:
    plt.plot(xx,errors[k],label=str(k))

plt.legend()
plt.grid()
plt.title("Похибка")
plt.show()


# підйом і спуск
up = sum(max(y[i]-y[i-1],0) for i in range(1,n))
down = sum(max(y[i-1]-y[i],0) for i in range(1,n))

print("Підйом:",up)
print("Спуск:",down)


grad = np.gradient(yy,xx)*100

print("Max підйом %:",np.max(grad))
print("Max спуск %:",np.min(grad))
print("Середній %:",np.mean(np.abs(grad)))


mass = 80
g = 9.81

work = mass*g*up

print("Робота кДж:",work/1000)
print("Енергія ккал:",work/4184)