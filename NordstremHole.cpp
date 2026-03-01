#define _USE_MATH_DEFINES
#include <iostream>
#include <cmath>
#include <fstream>
#include <boost/math/quadrature/tanh_sinh.hpp>
#include <vector>
#include <cstdlib>
#include <string>

using namespace std;
using namespace boost::math::quadrature;

struct ImageResult {
	vector<double> impactParameter; //прицельный параметр для каждого луча
	vector<double> eta;
	vector<double> LHSArray;
	vector<double> RHS1; //массив для первичных лучей k=1
	vector<double> RHS2; //массив для вторичных лучей k=2
	vector<double> RHS3; //массив для третичных лучей k=3
	vector<int> rayCount; //общее количество лучей
};

template<typename XContainer, typename YContainer>
double simpson(const XContainer& x, const YContainer& y, int N) {
	size_t n = N - 1;  

	double integral = 0.0;
	double h;
	for (size_t i = 0; i < n; i += 2) {
		if (i + 2 > n) {
			h = x[i + 1] - x[i];
			integral += 0.5 * h * (y[i] + y[i + 1]);
		}
		else {
			h = x[i + 2] - x[i];
			integral += h / 6.0 * (y[i] + 4 * y[i + 1] + y[i + 2]);
		}
	}
	return integral;
}

double RHS(double eta, double theta, int k) {
	double rad = M_PI / 180.0;
	eta *= rad;
	theta *= rad;
	return k * M_PI - acos(sin(eta) * tan(theta) / sqrt(sin(eta) * sin(eta) * tan(theta) * tan(theta) + 1));
}

double turnPoint(double u, double b, double q) {
	return 1 / (b * b) - u * u * (1 - u + q*q*u*u);
}

double LHS(double b, double r, double rs, int ut, double q) {
	double u = 0;
	double du = 1.0 / r / 1000;
	double integralFirst = 0;
	double integralSecond = 0;
	bool isTurnPoint = true; //Наличие точки поворта
	int N = 1000;
	if (turnPoint(u, b , q) < 0) {
		isTurnPoint = false;
	}

	double* xArrayFirst = new double[N];
	double* yArrayFirst = new double[N]; //массив значений фукнции LHS для интегрирования. Первый массив это общий массив значений, без учета поворота
	for (int i = 0; i < N; i++) {
		xArrayFirst[i] = 0;
		yArrayFirst[i] = 0;
	}
	int i = 1;
	int ii = 0;
	while (i < 1000 && isTurnPoint) {
		yArrayFirst[i - 1] = 1 / sqrt(1.0 / (b * b)
			- xArrayFirst[i - 1] * xArrayFirst[i - 1]
			* (1 - xArrayFirst[i - 1] + xArrayFirst[i - 1] * xArrayFirst[i - 1] * q * q));
		xArrayFirst[i] = xArrayFirst[i - 1] + du;
		i++;
		ii = i;
	}
	double* xArraySecond = new double[N];
	double* yArraySecond = new double[N]; //Второй массив значений с учетом точки поворта
	for (int i = 0; i < N; i++) {
		xArraySecond[i] = 0;
		yArraySecond[i] = 0;
	}

	if (ut == 1) { //Если точка поворота ымеется
		i = 1;
		du = (1.0 / r - 1.0 / rs) / 1000;
		u = 1.0 / r;
		xArraySecond[0] = 1.0 / rs;
		while (i < 1000) {
			yArraySecond[i - 1] = 1 / sqrt(1.0 / (b * b)
				- xArraySecond[i - 1] * xArraySecond[i - 1]
				* (1 - xArraySecond[i - 1] + xArraySecond[i - 1] * xArraySecond[i - 1] * q * q));
			xArraySecond[i] = xArraySecond[i - 1] + du;
			u += du;
			i++;
		}
		integralSecond = simpson(xArraySecond, yArraySecond, ii);
	}
	integralFirst = simpson(xArrayFirst, yArrayFirst, ii);

	delete[] xArrayFirst;
	delete[] yArrayFirst;
	delete[] xArraySecond;
	delete[] yArraySecond;

	double val = integralFirst + integralSecond;

	return val;
}

double rIsco(double q) {
	double q2 = q * q;
	double q4 = q2 * q2;
	double fraction = (1 - 3 * q2) * pow(2, 1.0 / 3.0) / pow(2 - 9 * q2 + 8 * q4 + sqrt(q4 * (5 - 36 * q2 + 64 * q4)), 1.0 / 3.0);
	return 1 + fraction + (1 - 3 * q2) / fraction;
}

double Fe(double rOrbit, double risco, double q) {
	double MassRate = 2 * 6e24;
	double q2 = q * q;
	double q4 = q2 * q2;
	tanh_sinh<double> integrator;
	auto IntegralFunction = [&](double r) {
		if (-2 * q * q + r <= 0) {
			cout << "returned 0 " << endl;
			return 0.0;
		}
		return (-8 * q4 + 9 * q2 * r + r * r * (r - 3)) / (sqrt(2 * (r - 2 * q2)) * (4 * q2 + r * (2 * r - 3)));// Эта формула получена из Wolfram, единицы измерения: 2GM/c^2=1
		};

	return 3 * MassRate * (-8 * q2 + 3 * rOrbit)
		/ (4 * M_PI * rOrbit * rOrbit * sqrt(2) * sqrt(rOrbit) * sqrt(-2 * q2 + rOrbit) * sqrt(q2 / (-1 + rOrbit) + rOrbit) * (4 * q2 + rOrbit * (-3 + 2 * rOrbit)))
		* integrator.integrate(IntegralFunction, risco, rOrbit);
}

double g(double r, double b, double eta, double theta, double q) {
	double rad = M_PI / 180.0;
	eta *= rad;
	theta *= rad;
	return (2 * r * r + (sqrt(2) * b * sqrt(-2 * q * q + r) * cos(eta) * sin(theta))) / (r * r * sqrt(4 + (8 * q * q - 6 * r) / (r * r)));
}

double Fo(double r, double b, double eta, double theta, double risco, double q) {
	double rad = M_PI / 180.0;
	eta *= rad;
	theta *= rad;
	if (-2 * q * q + r < 0) {
		return 0.0;
	}
	double g4 = g(r, b, eta, theta, q) * g(r, b, eta, theta, q) * g(r, b, eta, theta, q) * g(r, b, eta, theta, q);
	return Fe(r, risco, q) / g4;
}

ImageResult image(double r, double theta, double q) {
	ImageResult result;
	int N = 5000;
	double* bArray = new double[N];
	double* utArray = new double[N];// Массив точек поворота

	double u;
	double du;
	int i = 1;
	int turningRaysBeyondObserverCount = 0; //луч имеет точку поворота между источником и наблюдателем, то есть это траектория с отражением
	int nonTurningRayCount = 0; //количество прямых, не отражённых, лучей
	int j;
	int firstTurningRayIndex = 0; //индекс первого b, для которого появляется точка поворота

	for (int i = 0; i < N; i++) {
		utArray[i] = 0;
		bArray[i] = 0;
	}
	bArray[0] = 1;
	utArray[0] = 1; 
	for (i; i < 5000 ; i++) {
		bArray[i] = bArray[i - 1] + 0.0003 * r;  
		j = 0;
		du = 1.0 / 10000.0;
		u = du;
		while (j < 10000) {
			if (turnPoint(u, bArray[i - 1], q) < 0 && turnPoint(u - du, bArray[i - 1], q) > 0) {
				utArray[i - 1] = u - du;
				j = 10000;
			}
			u += du;
			j++;
		}
		if (i % 1000 == 0) {
			cout << "i = " << i << "\t" << bArray[i - 1] << "\t" << 1.0 / utArray[i - 1] << endl;
		}
		if (utArray[i - 1] > 0 && utArray[i - 1] > 1.0 / r) {
			turningRaysBeyondObserverCount++;
		}
		if (utArray[i - 1] > 1.0 / r || utArray[i - 1] < 0 || utArray[i - 1] == 0) {
			nonTurningRayCount++;
		}
		if (i > 1 && utArray[i - 2] == 0 && utArray[i - 1] > 0) {
			firstTurningRayIndex = i - 1;
		}
	}

	result.impactParameter.resize(nonTurningRayCount + turningRaysBeyondObserverCount);
	result.LHSArray.resize(nonTurningRayCount + turningRaysBeyondObserverCount);
	i = 0;

	for (i; i < nonTurningRayCount; i++) {
		result.LHSArray[i] = LHS(bArray[i], r, 0, 0, q);
		result.impactParameter[i] = bArray[i];
	}
	i = 0;

	while (i < turningRaysBeyondObserverCount) {
		result.LHSArray[turningRaysBeyondObserverCount + nonTurningRayCount - i - 1] = LHS(bArray[i + firstTurningRayIndex], 1.0 / (utArray[i + firstTurningRayIndex]), r, 1, q);
		result.impactParameter[nonTurningRayCount + turningRaysBeyondObserverCount - i - 1] = bArray[i + firstTurningRayIndex];
		i++;
	}

	int NN = 1000;

	result.rayCount.resize(1);
	result.rayCount[0] = nonTurningRayCount + turningRaysBeyondObserverCount;
	result.eta.resize(NN);
	result.eta[0] = 0;
	result.RHS1.resize(NN);
	result.RHS2.resize(NN);
	result.RHS3.resize(NN);

	j = 1;

	for (j; j < NN; j++) {
		result.RHS1[j - 1] = RHS(result.eta[j - 1], theta, 1);
		result.RHS2[j - 1] = RHS(result.eta[j - 1], theta, 2);
		result.RHS3[j - 1] = RHS(result.eta[j - 1], theta, 3);
		result.eta[j] = result.eta[j - 1] + 360.0 / NN;
	}

	delete[] bArray;
	delete[] utArray;
	bArray = nullptr;
	utArray = nullptr;

	return result;
}

int main()
{
	double q = 0;
	double risco = rIsco(q);
	double theta = 45;
	double dr = (15 - risco)/9.0;
	double r;
	
	int k;

	ImageResult result;

	for (int in = 0; in <= 40; in++) {


		ofstream fileXiso1("xiso1.txt");
		ofstream fileYiso1("yiso1.txt");
		ofstream fileXiso2("xiso2.txt");
		ofstream fileYiso2("yiso2.txt");
		ofstream fileXiso3("yiso3.txt");
		ofstream fileYiso3("yiso3.txt");

		ofstream fileX1("X1.txt");
		ofstream fileY1("Y1.txt");
		ofstream fileX2("X2.txt");
		ofstream fileY2("Y2.txt");
		ofstream fileX3("X3.txt");
		ofstream fileY3("Y3.txt");

		ofstream fileZ1("z1.txt");
		ofstream fileZ2("z2.txt");
		ofstream fileZ3("z2.txt");
		ofstream fileFlux1("flux1.txt");
		ofstream fileFlux2("flux2.txt");
		ofstream fileFlux3("flux3.txt");

		ofstream fileXlast1("xlast1.txt");
		ofstream fileYlast1("ylast1.txt");
		ofstream fileXlast2("xlast2.txt");
		ofstream fileYlast2("ylast2.txt");
		ofstream fileXlast3("ylast3.txt");
		ofstream fileYlast3("ylast3.txt");

		for (int i = 0; i < 10; i++) {
			r = risco + i * dr;
			result = image(r, theta, q);
			int count = result.rayCount[0];
			cout << "step number: " << i << endl;
			for (int j = 1; j < 1000; j++) {
				k = 1;
				while (k < count) {
					if (result.LHSArray[k - 1]< result.RHS1[j - 1]
						&& result.LHSArray[k]>result.RHS1[j - 1]) {
						if (i == 0) {
							fileXiso1 << result.impactParameter[k - 1] * cos(result.eta[j - 1] * M_PI / 180.0) << endl;
							fileYiso1 << result.impactParameter[k - 1] * sin(result.eta[j - 1] * M_PI / 180.0) << endl;
						}
						if (i == 9) {
							fileXlast1 << result.impactParameter[k - 1] * cos(result.eta[j - 1] * M_PI / 180.0) << endl;
							fileYlast1 << result.impactParameter[k - 1] * sin(result.eta[j - 1] * M_PI / 180.0) << endl;
						}
						fileX1 << result.impactParameter[k - 1] * cos(result.eta[j - 1] * M_PI / 180.0) << endl;
						fileY1 << result.impactParameter[k - 1] * sin(result.eta[j - 1] * M_PI / 180.0) << endl;
						fileFlux1 << Fo(r, result.impactParameter[k - 1], result.eta[j - 1], theta, risco, q) << endl;
						fileZ1 << g(r, result.impactParameter[k - 1], result.eta[j - 1], theta, q) << endl;
					}
					k++;
				}
				k = 1;
				while (k < count) {
					if (result.LHSArray[k - 1]< result.RHS2[j - 1]
						&& result.LHSArray[k]>result.RHS2[j - 1]) {
						if (i == 0) {
							fileXiso2 << result.impactParameter[k - 1] * cos(result.eta[j - 1] * M_PI / 180.0) << endl;
							fileYiso2 << result.impactParameter[k - 1] * sin(result.eta[j - 1] * M_PI / 180.0) << endl;
						}
						if (i == 9) {
							fileXlast2 << result.impactParameter[k - 1] * cos(result.eta[j - 1] * M_PI / 180.0) << endl;
							fileYlast2 << result.impactParameter[k - 1] * sin(result.eta[j - 1] * M_PI / 180.0) << endl;
						}
						fileX2 << result.impactParameter[k - 1] * cos(result.eta[j - 1] * M_PI / 180.0) << endl;
						fileY2 << result.impactParameter[k - 1] * sin(result.eta[j - 1] * M_PI / 180.0) << endl;
						fileFlux2 << Fo(r, result.impactParameter[k - 1], result.eta[j - 1], theta, risco, q) << endl;
						fileZ2 << g(r, result.impactParameter[k - 1], result.eta[j - 1], theta, q) << endl;
					}
					k++;
				}
				k = 1;
				while (k < count) {
					if (result.LHSArray[k - 1]< result.RHS3[j - 1]
						&& result.LHSArray[k]>result.RHS3[j - 1]) {
						if (i == 0) {
							fileXiso3 << result.impactParameter[k - 1] * cos(result.eta[j - 1] * M_PI / 180.0) << endl;
							fileYiso3 << result.impactParameter[k - 1] * sin(result.eta[j - 1] * M_PI / 180.0) << endl;
						}
						if (i == 9) {
							fileXlast3 << result.impactParameter[k - 1] * cos(result.eta[j - 1] * M_PI / 180.0) << endl;
							fileYlast3 << result.impactParameter[k - 1] * sin(result.eta[j - 1] * M_PI / 180.0) << endl;
						}
						fileX3 << result.impactParameter[k - 1] * cos(result.eta[j - 1] * M_PI / 180.0) << endl;
						fileY3 << result.impactParameter[k - 1] * sin(result.eta[j - 1] * M_PI / 180.0) << endl;
						fileFlux3 << Fo(r, result.impactParameter[k - 1], result.eta[j - 1], theta, risco, q) << endl;
						fileZ3 << g(r, result.impactParameter[k - 1], result.eta[j - 1], theta, q) << endl;
					}
					k++;
				}
			}
		}
		string command =
			"py D:/Projects/forGraphics/forGraphics.py " + to_string(in);
		system(command.c_str());
		//theta = in;
		q += 0.0125;
	}
}
